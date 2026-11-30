// 自检脚本：抽取页面中的纯解析/几何函数，跑边界用例
const fs = require('fs');
const path = require('path');
const html = fs.readFileSync(path.join(__dirname, 'geology_field_map.html'), 'utf8');
const blocks = [...html.matchAll(/<script(?:[^>]*)>([\s\S]*?)<\/script>/g)].map(m => m[1]);
const main = blocks[blocks.length - 1];
const start = main.indexOf('function rad(d)');
const end = main.indexOf('// ---- attitude symbol');
if (start < 0 || end < 0) { console.error('extract failed'); process.exit(1); }
const prelude = 'var PI=Math.PI,AXIS=6378245.0,EE=0.00669342162296594323,R=6371008.8;';
const code = prelude + main.slice(start, end) +
  '\nreturn {parseTable,parseCoord,splitLine,findCol,wgs2gcj,gcj2wgs,bearing,haversine,norm180,toWgs,rad,deg};';
global.document = { getElementById: (id) => (id === 'cs' ? { value: 'WGS84' } : null) };
const F = new Function(code)();

const cases = [
  ['A 5 列无表头 lon,lat,alt,dd,dip', '119.307084,30.978639,67,260,24\n119.308448,30.979272,75,275,32'],
  ['B 4 列 lon,lat,dd,dip', '119.307084,30.978639,260,24'],
  ['C 备注含逗号+引号', 'name,lon,lat,dipDir,dip,alt,note\nD01,119.307084,30.978639,260,24,67,"西坡,近沟"'],
  ['D 中文表头', '点号,经度,纬度,倾向,倾角,高程\nD01,119.307084,30.978639,260,24,67'],
  ['E 度分秒', 'D01,119°18\'25.5",30°58\'43.1",260,24,67'],
  ['F 越界坐标', '0,0,10,90,10'],
  ['G 十进制带 N/E', 'D01,119.307084E,30.978639N,260,24,67'],
  ['H 多余空格', ' D01 , 119.307084 , 30.978639 , 260 , 24 ']
];
for (const [name, txt] of cases) {
  let r;
  try { r = F.parseTable(txt); } catch (e) { console.log(name, '-> THROW', e.message); continue; }
  const p = r[0];
  console.log(name, '-> n=' + r.length,
    p ? JSON.stringify({ id: p.id, lon: +p.lon.toFixed(6), lat: +p.lat.toFixed(6), alt: p.alt, dd: p.dipDir, dip: p.dip, note: p.note }) : 'null');
}

// 几何自检
const g = F.wgs2gcj(116.397455, 39.909187);
const back = F.gcj2wgs(g[0], g[1]);
console.log('WGS->GCJ roundtrip err(deg):', Math.hypot(back[0] - 116.397455, back[1] - 39.909187).toExponential(2));
console.log('bearing E/N:', F.bearing({ lon: 0, lat: 0 }, { lon: 1, lat: 0 }).toFixed(2),
  F.bearing({ lon: 0, lat: 0 }, { lon: 0, lat: 1 }).toFixed(2));
console.log('haversine 1deg:', F.haversine({ lon: 0, lat: 0 }, { lon: 1, lat: 0 }).toFixed(1));

// 与 Python 侧（section_prep.py）交叉验证：D01 -> D09
const A = { lon: 119.307084, lat: 30.978639 }, B = { lon: 119.328759, lat: 30.977797 };
console.log('D01->D09 az/len:', F.bearing(A, B).toFixed(2), F.haversine(A, B).toFixed(1),
  '(expect 92.59 / 2068.5)');
