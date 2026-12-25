#pragma once
#include "baseline.hpp"
// Independent C++ floating-point construction from common coefficients. No reference breakpoints.
constexpr double tieTol=1e-12;
struct Line {
    double b=0.,m=0.;
    double eval(double u)const{return b+m*u;}
};
struct Extreme{
    Line lo,hi;double value;
    inline void offer(Line a,double u){
        double y=a.eval(u);
        if(y>value+tieTol){value=y;lo=hi=a;}
        else if(y>=value-tieTol){
            value=max(value,y);
            if(a.m<lo.m)lo=a;
            if(a.m>hi.m)hi=a;
        }
    }
};
inline Line sum(Line f,Line g,double w){return {(f.b+g.b)*w,(f.m+g.m)*w};}
inline Extreme active(const Cell& c,double u){
    Extreme best{{0,0},{0,0},0},prefix[2]={{{},{},-1e100},{{},{},-1e100}};
    for(int j=0;j<c.n;++j){
        const Node& e=c.p[j];
        for(int t=0;t<2;++t){
            double s=t?1.:-1.;
            Line cur{s*e.b-V*e.i,s*e.m-V*e.w};
            if(j>0&&j+1<c.n){
                best.offer({s*e.b-A,s*e.m},u);
                best.offer({cur.b-s*c.p[0].b,cur.m-s*c.p[0].m},u);
            }
            if(j>=2){
                double w=(j+1<c.n)?.5:1.;
                best.offer(sum(cur,prefix[t].lo,w),u);
                if(prefix[t].lo.m!=prefix[t].hi.m)best.offer(sum(cur,prefix[t].hi,w),u);
            }
            if(j)prefix[t].offer({-cur.b,-cur.m},u);
        }
    }
    return best;
}
struct Piece{double a,b;Line q;};
struct Pieces{
    Piece tab[128];int n=0;
    void emit(double a,double b,Line q){
        if(a>b)return;
        if(n&&abs(tab[n-1].q.b-q.b)<=tieTol&&abs(tab[n-1].q.m-q.m)<=tieTol){
            tab[n-1].b=b;return;
        }
        must(n<128,"representation capacity");tab[n++]={a,b,q};
    }
};
inline bool restrictBy(double b,double m,double& a,double& h){
    if(m>0.)h=min(h,-b/m);
    else if(m<0.)a=max(a,-b/m);
    else if(b>0.)return false;
    return a<=h;
}
void subdivide(const Cell& c,double a,double b,Line L,Line R,Pieces& out,int depth=0){
    must(depth<100,"unexpected envelope depth");
    if(abs(L.b-R.b)<=tieTol&&abs(L.m-R.m)<=tieTol){out.emit(a,b,L);return;}
    double u=(L.b-R.b)/(R.m-L.m);
    if(!(u>a && u<b)){
        // A tie inside the roundoff band at an endpoint is resolved by the inward line.
        if(L.eval(a)>=R.eval(a)-tieTol&&L.eval(b)>=R.eval(b)-tieTol)out.emit(a,b,L);
        else if(R.eval(a)>=L.eval(a)-tieTol&&R.eval(b)>=L.eval(b)-tieTol)out.emit(a,b,R);
        else throw runtime_error("invalid affine support intersection");
        return;
    }
    auto X=active(c,u);
    if(X.value<=L.eval(u)+tieTol){out.emit(a,u,L);out.emit(u,b,R);return;}
    subdivide(c,a,u,L,X.lo,out,depth+1);
    subdivide(c,u,b,X.hi,R,out,depth+1);
}
inline void domain(const Cell& c,Pieces& legal){
    const auto &x=c.p[0],&y=c.p[c.n-1];
    double a=0,b=1;
    for(double s:{-1.,1.}){
        if(!restrictBy(s*x.b-A,s*x.m,a,b)||!restrictBy(s*y.b-A,s*y.m,a,b)||
           !restrictBy(s*(y.b-x.b)-25*V,s*(y.m-x.m),a,b))return;
    }
    Pieces hard;
    auto L=active(c,a);
    if(a==b)hard.emit(a,b,L.hi);
    else subdivide(c,a,b,L.hi,active(c,b).lo,hard);
    Piece point{};bool single=false;
    for(int j=0;j<hard.n;++j){
        auto [l,r,q]=hard.tab[j];
        if(!restrictBy(q.b-B,q.m,l,r))continue;
        if(l==r){point={l,r,q};single=true;continue;}
        legal.emit(l,r,q);
    }
    if(!legal.n&&single)legal.emit(point.a,point.b,point.q);
}
inline int constructColumn(const Cell& c,int k,double u,double R,Store& s,int first){
    const double d=k+u;
    if(int(s.vertices.size())>first&&s.vertices.back().d==d)
        return int(s.vertices.size())-1;
    double times[MAXN],f[MAXN],low[MAXN],high[MAXN];int n=0;
    for(int j=0;j<c.n;++j){
        double t=when(c.p[j],u);
        if(n&&t==times[n-1])continue;
        times[n]=t;f[n]=at(c.p[j],u);++n;
    }
    for(int j=0;j<n;++j){
        double w=(j==0||j+1==n)?0.:R;
        low[j]=max(-A,f[j]-w);high[j]=min(A,f[j]+w);
        if(j){
            double travel=V*(times[j]-times[j-1]);
            low[j]=max(low[j],low[j-1]-travel);high[j]=min(high[j],high[j-1]+travel);
        }
    }
    int pos=int(s.angles.size());s.angles.resize(pos+n);
    for(int j=n-1;j>=0;--j){
        if(j+1<n){
            double travel=V*(times[j+1]-times[j]),y=s.angles[pos+j+1];
            low[j]=max(low[j],y-travel);high[j]=min(high[j],y+travel);
        }
        // If a zero-width interval is reversed by roundoff, keep the lower value.
        // Validation checks the resulting physical and optimality residuals explicitly.
        must(low[j]<=high[j]+tol,"empty propagated interval");
        s.angles[pos+j]=max(low[j],min(high[j],f[j]));
    }
    s.vertices.push_back({d,R,pos,n});
    return int(s.vertices.size())-1;
}
inline void constructWindow(const Cell* c,Store& s){
    int first=int(s.vertices.size());
    for(int k=0;k<4;++k){
        Pieces legal;domain(c[k],legal);
        s.ranges.push_back({int(s.spans.size()),legal.n});
        for(int i=0;i<legal.n;++i){
            const auto [a,b,q]=legal.tab[i];
            int left=constructColumn(c[k],k,a,q.eval(a),s,first);
            int right=constructColumn(c[k],k,b,q.eval(b),s,first);
            s.spans.push_back({a,b,left,right});
        }
    }
}
