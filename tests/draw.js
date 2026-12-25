// Run node tests/draw.js to regenerate the README plot from the bundled shot.
'use strict';
const fs = require('node:fs'), path = require('node:path');
const assert = require('node:assert/strict');
const api = require('../docs/interval.js');
const example = api.examples[0];
const base = api.solve(example.raw, example);
const shared = api.solve(example.raw, {...example, B: base.model.D.out()});
const time = api.numberF(example.t);
const delays = [base.z.a, base.z.b];
const fits = delays.map(d => api.one(base.rows, base.z, d));
const locked = delays.map(d => api.bake(shared, d));
const angle = fit => api.at(fit.events, 'x', time).num();
const ref = api.at(base.rows, 'g', time).num();
const cost = base.model.D.num(), peak = base.R.num();
assert.deepEqual([peak, cost, ref, ...fits.map(angle), ...locked.map(angle)],
                 [1.2, 2.4, 9.6, 8.4, 10.8, 9.6, 9.6]);
const text = (x, y, value, size, fill='#2e2233', weight=500, anchor='start') =>
  `<text x="${x}" y="${y}" font-size="${size}" fill="${fill}" font-weight="${weight}" text-anchor="${anchor}">${value}</text>`;
function chart(offset, title, curves, color, bg, label) {
  const xs = curves.map(c => Math.round(306 + (angle(c)-ref)*124));
  const ys = [130,226];
  return `<g transform="translate(${offset} 94)">
  <rect width="514" height="320" rx="19" fill="${bg}"/>
  ${text(26,42,title,26,'#302134',700)}
  ${text(26,72,label,19,color,600)}
  <path d="M306 94V261" stroke="#705c70" stroke-width="2" stroke-dasharray="4 7"/>
  <path d="M${xs[0]} 130 L${xs[1]} 226" fill="none" stroke="${color}" stroke-width="5" opacity="0.68"/>
  ${ys.map((y,i)=>`
  ${text(26,y+6,delays[i].out()+' ms',20,'#534450',600)}
  <path d="M129 ${y}H483" stroke="#6c5564" opacity=".32" stroke-width="2"/>
  <circle cx="${xs[i]}" cy="${y}" r="16" fill="${color}" stroke="#fff" stroke-width="3"/>
  <circle cx="${xs[i]}" cy="${y}" r="4.5" fill="#fff"/>
  ${text(xs[i]+(i?-25:25),y+(i?25:-10),angle(curves[i])+'°',23,color,700,i?'end':'start')}`).join('')}
  ${text(26,293,'Head delay',15,'#604e5b',600)}
  ${text(306,293,'Target '+ref+'°',17,'#604e5b',600,'middle')}
  </g>`;
}
const svg = `<svg viewBox="0 0 1080 430" width="1080" height="430" xmlns="http://www.w3.org/2000/svg" font-family="Arial, Helvetica, sans-serif" role="img" aria-labelledby="title desc">
<title id="title">World gaze at a fixed playback time of ${time.out()} ms</title>
<desc id="desc">For delays of 40 and 80 ms, independent minimum-error fits differ by 2.4 degrees. Allowing a higher peak error lets both timings use a shared world curve.</desc>
<rect width="1080" height="430" rx="26" fill="#291e32"/>
<g transform="translate(30 24)">
<path d="M3 22Q30-11 61 22Q33 55 3 22Z" fill="#ffb42b"/><circle cx="37" cy="22" r="14" fill="#fa6033"/><circle cx="38" cy="22" r="9" fill="#291c2e"/><circle cx="42" cy="17" r="3.5" fill="#fff7e9"/>
</g>
${text(111,56,'World gaze at '+time.out()+' ms',30,'#fff5e8',700)}
${text(1048,55,'SYNTHETIC SHOT    /    YAW',17,'#ffc573',700,'end')}
${chart(16,'Separate optimal fits',fits,'#b63220','#fff1e0','2.4° apart  ·  '+peak+'° peak error per fit')}
${chart(550,'One shared curve',locked,'#006762','#e7f6ef','0° apart  ·  '+cost+'° peak error over the shot')}
</svg>\n`;
const output = path.resolve(__dirname, '../assets/gaze.svg');
if (process.argv.includes('--check')) assert.equal(fs.readFileSync(output,'utf8'),svg);
else fs.writeFileSync(output,svg);
