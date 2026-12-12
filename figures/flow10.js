const pptxgen = require('pptxgenjs');
const p = new pptxgen();
p.defineLayout({ name: 'FLOW', width: 7.6, height: 9.25 });
p.layout = 'FLOW'; p.author = 'Tien Manh Huynh'; p.company = ''; p.title = 'Figure 1';
const s = p.addSlide(); s.background = { color: 'FFFFFF' };
const F = 'Arial', INK = '111111', NAVY = '1F3B5A', RED = '8E1F2F', GREY = '4A4743', EXF = 'F2F0EC', EXL = '8C867E';
const TNAVY = 'E3E9F0', TRED = 'F2E3E6';
const base = { fontFace: F, color: INK, valign: 'middle', lineSpacingMultiple: 1.0, paraSpaceBefore: 0, paraSpaceAfter: 0 };
function box(x, y, w, h, runs, o = {}) {
  s.addText(runs, Object.assign({}, base, { x, y, w, h, fontSize: 10.5, align: 'center', margin: [2, 4, 2, 4],
    shape: p.shapes.RECTANGLE, fill: { color: o.fill || 'FFFFFF' }, line: { color: o.line || INK, width: o.lw || 1 } }, o.extra || {}, { objectName: o.name || 'Box' }));
}
const B = (t, br = true) => ({ text: t, options: { bold: true, breakLine: br } });
const N = (t, br = true) => ({ text: t, options: { breakLine: br } });
function line(x1, y1, x2, y2, arrow, name) {
  const o = { x: Math.min(x1, x2), y: Math.min(y1, y2), w: Math.abs(x2 - x1), h: Math.abs(y2 - y1), line: { color: INK, width: 1 }, objectName: name || 'Line' };
  if (arrow) { if (x2 < x1 || y2 < y1) o.line.beginArrowType = 'triangle'; else o.line.endArrowType = 'triangle'; }
  s.addShape(p.shapes.LINE, o);
}
const ex = (x, y, w, h, runs, name) => box(x, y, w, h, runs, { fill: EXF, line: EXL, lw: 0.75, name, extra: { align: 'left', fontSize: 9.5, margin: [3, 6, 3, 6] } });
const lab = (t, x, y, w, h, o) => s.addText(t, Object.assign({}, base, { x, y, w, h, fontSize: 9.5, align: 'center', margin: 0 }, o));

// trunk
const cx = 3.3, bw = 2.6, ex0 = 4.85, exw = 2.63;
box(cx - bw / 2, 0.15, bw, 0.5, [B('NHANES 1999–2004'), N('n = 31 126', false)], { name: 'Start' });
line(cx, 0.65, cx, 1.40, true, 'A1');
ex(ex0, 0.80, exw, 0.42, [N('Aged <30 or >79 years, or not examined'), B('n = 20 074', false)], 'Excl age');
line(cx, 1.01, ex0, 1.01, true, 'A1 side');
box(cx - bw / 2, 1.40, bw, 0.5, [B('Aged 30–79 years, examined'), N('n = 11 052', false)], { name: 'Examined' });
line(cx, 1.90, cx, 3.38, true, 'A2');
ex(ex0, 2.08, exw, 1.12, [B('Excluded, n = 3175'), N('Pregnant, 315'), N('Self-reported CVD, 1334'), N('Not eligible for mortality linkage, 14'), N('Missing PREVENT inputs, 1508'), N('Missing FIB-4 components, 4', false)], 'Excl base');
line(cx, 2.64, ex0, 2.64, true, 'A2 side');
box(cx - bw / 2, 3.38, bw, 0.5, [B('Analytic sample'), N('n = 7877', false)], { name: 'Base', lw: 1.5 });

// split
const L = 2.4, R = 5.2, w2 = 2.6;
line(cx, 3.88, cx, 4.05, false, 'Split'); line(L, 4.05, R, 4.05, false, 'Split h');
line(L, 4.05, L, 4.22, true, 'To L'); line(R, 4.05, R, 4.22, true, 'To R');
box(L - w2 / 2, 4.22, w2, 0.38, [B('Statin decisions', false)], { fill: NAVY, line: NAVY, name: 'Head L', extra: { color: 'FFFFFF', fontSize: 11 } });
box(R - w2 / 2, 4.22, w2, 0.38, [B('Cardiac biomarker testing', false)], { fill: RED, line: RED, name: 'Head R', extra: { color: 'FFFFFF', fontSize: 11 } });

// left branch (exclusions to the left)
const lx = 0.12, lw = 2.08;
line(L, 4.60, L, 5.38, true, 'L1');
ex(lx, 4.78, lw, 0.42, [N('Lipid-lowering medication'), B('n = 891', false)], 'Excl statin');
line(L, 4.99, lx + lw, 4.99, true, 'L1 side');
box(L - w2 / 2, 5.38, w2, 0.5, [B('Statin-naive adults'), N('n = 6986', false)], { line: NAVY, name: 'Statin naive' });
line(L, 5.88, L, 7.36, true, 'L2');
ex(lx, 6.06, lw, 1.12, [B('Outside the risk-based'), B('pathway, n = 1672'), N('Diabetes at 40–75 years, 594'), N('eGFR <60 mL/min/1.73 m², 217'), N('Non-HDL-C ≥220 mg/dL, 397'), N('Non-HDL-C <100 mg/dL, 464', false)], 'Excl risk');
line(L, 6.62, lx + lw, 6.62, true, 'L2 side');
box(L - w2 / 2, 7.36, w2, 0.55, [B('Statin decision cohort'), N('n = 5314, 219 cardiovascular deaths', false)], { line: NAVY, lw: 1.5, name: 'Statin cohort', extra: { fill: { color: TNAVY } } });

// right branch (exclusions to the right)
const rx = 5.4, rw = 2.08;
line(R, 4.60, R, 7.36, true, 'R1');
ex(rx, 4.78, rw, 0.42, [N('NT-proBNP not measured'), B('n = 582', false)], 'Excl bnp');
line(R, 4.99, rx, 4.99, true, 'R1 side');
box(R - w2 / 2, 7.36, w2, 0.55, [B('Cardiac biomarker cohort'), N('n = 7295 (hs-cTnT in 7277)', false)], { line: RED, lw: 1.5, name: 'Biomarker cohort', extra: { fill: { color: TRED } } });

// tiers
line(L, 7.91, L, 8.08, false, 'L3'); line(R, 7.91, R, 8.08, false, 'R3');
lab('10-year PREVENT-ASCVD risk', 0.12, 8.08, 3.62, 0.22, { italic: true, color: NAVY, objectName: 'Tier title L' });
lab('10-year PREVENT-HF risk', 3.86, 8.08, 3.62, 0.22, { italic: true, color: RED, objectName: 'Tier title R' });
[['<3%', '3516'], ['3% to <5%', '649'], ['5% to <10%', '792'], ['≥10%', '357']].forEach(([a, n], i) =>
  box(0.12 + i * 0.92, 8.32, 0.86, 0.46, [N(a), B(n, false)], { line: NAVY, lw: 0.75, name: 'Tier ' + a, extra: { fontSize: 9.5 } }));
[['<5%, below the gate', '5236'], ['≥5%, tested by the gate', '2059']].forEach(([a, n], i) =>
  box(3.86 + i * 1.84, 8.32, 1.78, 0.46, [N(a), B(n, false)], { line: RED, lw: 0.75, name: 'Gate ' + a, extra: { fontSize: 9.5 } }));
lab('Guideline-indicated, n = 2362  ·  MASLD, n = 2648', 0.12, 8.88, 3.62, 0.24, { color: GREY, objectName: 'Sub L' });
lab('Guideline-indicated, n = 3957  ·  MASLD, n = 3884', 3.86, 8.88, 3.62, 0.24, { color: GREY, objectName: 'Sub R' });
p.writeFile({ fileName: (process.argv[2] || '.') + '/Figure1_flowchart_raw.pptx' }).then(() => console.log('ok'));
