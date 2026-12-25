#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int S=26, MAXN=51;
constexpr double V=48.0/5, A=22.0, B=2.0, tol=1e-7;
inline void must(bool ok,const char* message){if(!ok)throw runtime_error(message);}
struct Sample {double g[S],h[S];};
struct Node { double b,m,i,w; };
struct Cell { int n=0; Node p[MAXN]; };
struct Curve { double t[MAXN],y[MAXN]; };
struct Column { double d,r; int offset,n; };
struct Segment { double a,b; int l,h; };
struct Range { int offset,n; };
struct Query { int id; double u,t,ref; };
struct Mark { int id; double u,ref; };
// All arrays reserved outside measured batches. Packed payload is reported beside actual capacity.
struct Store {
    vector<Range> ranges;
    vector<Segment> spans;
    vector<Column> vertices;
    vector<double> angles;
    void reserve(int nw) {
        ranges.reserve(4*nw);spans.reserve(4*nw+max(8,nw/4));vertices.reserve(5*nw+max(8,nw/4));
        angles.reserve(nw*(5*S+16)+MAXN*8);
    }
    void clear(){ranges.clear();spans.clear();vertices.clear();angles.clear();}
    size_t payload()const{return ranges.size()*sizeof(Range)+spans.size()*sizeof(Segment)+vertices.size()*sizeof(Column)+angles.size()*sizeof(double);}
    size_t capacity()const{return ranges.capacity()*sizeof(Range)+spans.capacity()*sizeof(Segment)+vertices.capacity()*sizeof(Column)+angles.capacity()*sizeof(double);}
};
inline void coefficients(const Sample& z,Cell* cells) {
    for(int k=0;k<4;++k){
        Cell& c=cells[k];int n=0;
        for(int i=0;i<S;++i){
            double b=z.g[i]-z.h[max(0,i-k)];
            c.p[n++]={b,(z.g[i]-z.h[max(0,i-k-1)])-b,double(i),0.};
            if(i>=k && i<S-1)c.p[n++]={b,(z.g[i+1]-z.h[i-k])-b,double(i),1.};
        }
        c.n=n;
    }
}
inline double when(const Node& e,double u){return e.i+u*e.w;}
inline double at(const Node& e,double u){return e.b+u*e.m;}
inline double lerp0(double a,double b,double f){return a+(b-a)*f;}
inline int bracket(const Cell& c,double u,double t) {
    int lo=0,hi=c.n;
    while(lo+1<hi){int m=(lo+hi)>>1;if(when(c.p[m],u)<=t)lo=m;else hi=m;}
    return min(lo,c.n-2);
}
inline double play(double l,double r,double a,double b,double t){
    if(b<=a)return t<=a?l:r;
    return lerp0(l,r,min(1.,max(0.,(t-a)/(b-a))));
}
// D: all interior event labels are free. Lock at the two endpoints.
// With first and last known, two scalar free prefixes and direct lock tests suffice.
template<bool store>
inline double directR(const Cell& c,double u,Curve* work=nullptr) {
    const int n=c.n;
    const double first=at(c.p[0],u),last=at(c.p[n-1],u);
    double leftplus=-1e100,leftminus=-1e100,paired=0,ang=0,locked=0;
    if constexpr(store){work->t[0]=0.;work->y[0]=first;work->t[n-1]=25.;work->y[n-1]=last;}
    for(int j=1;j<n-1;++j) {
        const Node &e=c.p[j];double t=when(e,u),f=at(e,u),v=V*t;
        if constexpr(store){work->t[j]=t;work->y[j]=f;}
        ang=max(ang,abs(f));
        locked=max(locked,abs(f-first)-v);
        paired=max(paired,max((f-v)+leftminus,(-f-v)+leftplus));
        leftminus=max(leftminus,v-f);leftplus=max(leftplus,v+f);
    }
    double end=max(last+leftminus,-last+leftplus)-V*25;
    return max(max(0.,ang-A),max(.5*paired,max(locked,end)));
}
// Minimal lower cone max_j(f_j-c_j R - v |t_i-t_j|), with physical angle floor.
inline void directCurve(const Cell& c,double u,Curve& out){
    const int n=c.n;double R=directR<true>(c,u,&out);
    for(int i=1;i<n-1;++i)
        out.y[i]=max(max(-A,out.y[i]-R),out.y[i-1]-V*(out.t[i]-out.t[i-1]));
    for(int i=n-2;i>0;--i)
        out.y[i]=max(out.y[i],out.y[i+1]-V*(out.t[i+1]-out.t[i]));
}
// Single sample uses the same cone, with one partial maximum from each side of the bracket.
// The delay value is known legal. Domain identification is not charged to D.
inline double directPose(const Cell& c,double u,double t){
    int j=bracket(c,u,t),n=c.n;
    double r=directR<false>(c,u),a=when(c.p[j],u),b=when(c.p[j+1],u);
    double l=at(c.p[0],u),q=at(c.p[n-1],u)-V*25.;
    for(int i=1;i<=j;++i)l=max(l,at(c.p[i],u)-r+V*when(c.p[i],u));
    for(int i=j+1;i<n-1;++i)q=max(q,at(c.p[i],u)-r-V*when(c.p[i],u));
    double x=max(-A,max(l-V*a,q+V*a));
    double y=max(-A,max(l-V*b,q+V*b));
    return play(x,y,a,b,t);
}
struct Eval {const Column *left,*right;double u,x;int leftMap,rightMap;};
inline Eval pick(const Store& s,int id,double u){
    Range r=s.ranges[id];int j=r.offset;
    while(j+1<r.offset+r.n&&u>s.spans[j].b)++j;
    const Segment& g=s.spans[j];
    double x=g.b>g.a?min(1.,max(0.,(u-g.a)/(g.b-g.a))):0.;
    // At integer delay, G_i and H_j are collapsed by their actual time index.
    return {&s.vertices[g.l],&s.vertices[g.h],u,x,g.a==0?0:(g.a==1?1:-1),g.b==1?1:(g.b==0?0:-1)};
}
inline double previewR(const Store& s,int id,double u){
    auto z=pick(s,id,u);return lerp0(z.left->r,z.right->r,z.x);
}
inline int mapped(const Node& p,int j,int kind){return kind<0?j:int(p.i+kind*p.w);}
inline double previewY(const Store& s,const Eval& z,const Cell& c,int j){
    return lerp0(s.angles[z.left->offset+mapped(c.p[j],j,z.leftMap)],
                 s.angles[z.right->offset+mapped(c.p[j],j,z.rightMap)],z.x);
}
inline void previewCurve(const Store& s,int id,const Cell& c,double u,Curve& out){
    auto z=pick(s,id,u);
    for(int j=0;j<c.n;++j){out.t[j]=when(c.p[j],u);out.y[j]=previewY(s,z,c,j);}
}
inline double previewPose(const Store& s,int id,const Cell& c,double u,double t){
    auto z=pick(s,id,u);int j=bracket(c,u,t);
    return play(previewY(s,z,c,j),previewY(s,z,c,j+1),when(c.p[j],u),when(c.p[j+1],u),t);
}
