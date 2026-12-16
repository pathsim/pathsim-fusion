// component number: [column, row, label lines]
export const NODES: Record<number, [number, number, string[]]> = {
  6: [0, 0, ['Isotope', 'separation']],
  8: [1, 0, ['Storage and', 'management']],
  7: [2, 0, ['Isotope', 'adjustment']],
  2: [3, 0, ['Fuelling']],
  1: [3, 1, ['Plasma']],
  5: [0, 2, ['Exhaust', 'processing']],
  9: [1, 2, ['Secondary', 'pump']],
  4: [2, 2, ['Direct internal', 'recycling']],
  3: [3, 2, ['Chamber', 'pump']],
  10: [4, 0, ['Breeding', 'blanket']],
  11: [5, 0, ['Tritium', 'extraction']],
  13: [6, 0, ['Heat', 'exchanger']],
  14: [4, 1, ['Plasma-facing', 'components']],
  12: [5, 1, ['Coolant', 'purification']],
  15: [4, 2, ['Water', 'detritiation']],
  16: [5, 2, ['Gas', 'detritiation']],
  18: [6, 2, ['Stack']],
  17: [5, 3, ['Air', 'detritiation']],
};

type Pt = [number, number];
type Kind = 'flow' | 'choice' | 'neutron' | 'ion';
type Port = (id: number, offset?: number) => Pt;

export const HW = 60;
export const UP = 54;
export const DOWN = 62;
export const MID = -14;
export const ICON_W = 96;
export const ICON_H = 64;

// The portrait layout transposes the loops. Fold the last column underneath
// the heat exchanger so that all eighteen components fit in three columns.
function grid(position: (id: number) => Pt) {
  const x = (n: number) => position(n)[0];
  const y = (n: number) => position(n)[1];
  const left: Port = (n, offset = 0) => [x(n) - HW, y(n) + MID + offset];
  const right: Port = (n, offset = 0) => [x(n) + HW, y(n) + MID + offset];
  const top: Port = (n, offset = 0) => [x(n) + offset, y(n) - UP];
  const bottom: Port = (n, offset = 0) => [x(n) + offset, y(n) + DOWN];
  return { position, x, y, left, right, top, bottom };
}

const wide = grid((id) => {
  const [col, row] = NODES[id];
  return [128 + col * 168 + (col > 3 ? 72 : 0), 144 + row * 172];
});

const narrow = grid((id) => {
  const [col, row] = NODES[id];
  const last = id === 17 || id === 18;
  const column = last ? (id === 17 ? 2 : 1) : row;
  const level = last ? 6 : col;
  return [88 + column * 140, 110 + level * 146 + (level > 3 ? 64 : 0) + (last ? 90 : 0)];
});

export const landscape = { ...wide, viewBox: '0 0 1300 734', inner: [68, 18], outer: [812, 18] };
export const portrait = { ...narrow, viewBox: '0 0 456 1214', inner: [28, 20], outer: [28, 643] };

const { x: X, y: Y, left: L, right: R, top: T, bottom: B } = wide;
const { x, y, left: l, right: r, top: t, bottom: b } = narrow;
const between = (a: number, b: number) => (a + b) / 2;
const yTop = 44;
const yBelow0 = Y(6) + DOWN + 28;
const yBelow1 = Y(1) + DOWN + 28;
const yBelow2 = Y(5) + DOWN + 26;
const xLeft = 20;
const xMid = between(X(1), X(14)) + 10;
const returnLane = between(x(10), x(14));
const outerLane = 444;
const plasmaSplit = y(1) + 128;
export const joint: Pt = [xMid, Y(1) + MID - 9];
export const narrowJoint: Pt = [x(1) - 9, plasmaSplit];

interface Edge {
  from: number;
  to: number;
  wide: Pt[];
  narrow: Pt[];
  kind?: Kind;
  label?: string;
  at?: Pt;
  portraitLabel?: Pt;
  vertical?: boolean;
  anchor?: 'start' | 'middle' | 'end';
}

// Each stream has one identity, label and type. Only the routing changes.
export const edges: Edge[] = [
  { from: 6, to: 8, wide: [R(6), L(8)], narrow: [b(6), t(8)] },
  { from: 8, to: 7, wide: [R(8), L(7)], narrow: [b(8), t(7)] },
  { from: 7, to: 2, wide: [R(7), L(2)], narrow: [b(7), t(2)] },
  { from: 2, to: 1, wide: [B(2), T(1)], narrow: [r(2), l(1)],
    label: 'fuel', at: [X(2) + 8, between(B(2)[1], T(1)[1]) + 4], portraitLabel: [between(x(2), x(1)), y(2) - 52], anchor: 'start' },
  { from: 1, to: 3, wide: [B(1), T(3)], narrow: [r(1), l(3)],
    label: 'exhaust', at: [X(1) + 8, between(B(1)[1], T(3)[1]) + 4], portraitLabel: [between(x(1), x(3)), y(1) - 52], anchor: 'start' },
  { from: 3, to: 4, wide: [L(3), R(4)], narrow: [t(3), b(4)] },
  { from: 4, to: 9, wide: [L(4), R(9)], narrow: [t(4), b(9)] },
  { from: 9, to: 5, wide: [L(9), R(5)], narrow: [t(9), b(5)] },
  { from: 5, to: 6, wide: [T(5), B(6)], narrow: [l(5), r(6)] },
  { from: 4, to: 7, wide: [T(4), B(7)], narrow: [l(4), r(7)], kind: 'choice',
    label: 'recycled', at: [X(4) + 8, Y(1) + MID], portraitLabel: [x(1), y(4) + MID - 10], anchor: 'start' },
  { from: 10, to: 11, wide: [R(10), L(11)], narrow: [b(10), t(11)] },
  { from: 11, to: 13, wide: [R(11), L(13)], narrow: [b(11), t(13)] },
  { from: 13, to: 10, wide: [B(13, -20), [X(13) - 20, yBelow0], [X(10), yBelow0], B(10)],
    narrow: [r(13, -20), [returnLane, r(13, -20)[1]], [returnLane, r(10)[1]], r(10)],
    label: 'breeder returns', at: [X(11), yBelow0 - 7], portraitLabel: [returnLane - 6, y(11) + MID], vertical: true },
  { from: 11, to: 8, wide: [T(11), [X(11), yTop], [X(8), yTop], T(8)],
    narrow: [l(11), [12, l(11)[1]], [12, l(8)[1]], l(8)],
    label: 'extracted tritium', at: [between(X(8), X(11)), yTop - 7], portraitLabel: [30, y(7)], vertical: true },
  { from: 13, to: 12, wide: [B(13, 20), [X(13) + 20, Y(12) + MID], R(12)],
    narrow: [r(13, 20), [x(12) - 20, r(13, 20)[1]], b(12, -20)],
    label: 'permeation', at: [X(13) + 11, Y(12) + MID - 34], portraitLabel: [x(12) - 40, y(13) + 25], anchor: 'end' },
  { from: 14, to: 12, wide: [R(14), L(12)], narrow: [b(14), t(12)] },
  { from: 12, to: 15, wide: [B(12), [X(12), yBelow1], [X(15), yBelow1], T(15)],
    narrow: [r(12), [between(x(12), x(15)), r(12)[1]], [between(x(12), x(15)), l(15)[1]], l(15)] },
  { from: 16, to: 15, wide: [L(16), R(15)], narrow: [t(16), b(15)] },
  { from: 16, to: 18, wide: [R(16), L(18)], narrow: [b(16), [x(16), y(13) - 50], [x(18) + 20, y(13) - 50], t(18, 20)] },
  { from: 17, to: 15, wide: [L(17), [X(15) + 18, Y(17) + MID], B(15, 18)],
    narrow: [r(17), [outerLane, r(17)[1]], [outerLane, r(15, 18)[1]], r(15, 18)] },
  { from: 17, to: 18, wide: [R(17), [X(18), Y(17) + MID], B(18)], narrow: [l(17), r(18)] },
  { from: 15, to: 6, wide: [B(15, -18), [X(15) - 18, yBelow2], [xLeft, yBelow2], [xLeft, Y(6) + MID], L(6)],
    narrow: [r(15, -18), [outerLane, r(15, -18)[1]], [outerLane, 36], [x(6), 36], t(6)],
    label: 'recovered tritium', at: [X(9), yBelow2 - 7], portraitLabel: [332, 26] },
  { from: 1, to: 14, wide: [R(1, -9), L(14, -9)], narrow: [b(1, -9), t(14, -9)], kind: 'neutron',
    label: 'neutrons', at: [xMid - 8, Y(10) + MID + 60], portraitLabel: [144, plasmaSplit - 8], anchor: 'end' },
  { from: 1, to: 10, wide: [joint, [xMid, Y(10) + MID], L(10)], narrow: [narrowJoint, [x(10), plasmaSplit], t(10)], kind: 'neutron' },
  { from: 1, to: 14, wide: [R(1, 9), L(14, 9)], narrow: [b(1, 9), t(14, 9)], kind: 'ion',
    label: 'ions, neutrals', at: [between(X(1) + HW, X(14) - HW), Y(1) + MID + 28], portraitLabel: [326, plasmaSplit - 8] },
];

// A path through the points with rounded corners.
export const path = (pts: Pt[], r = 10) => {
  let d = `M${pts[0][0]} ${pts[0][1]}`;
  for (let i = 1; i < pts.length - 1; i++) {
    const [p, c, n] = [pts[i - 1], pts[i], pts[i + 1]];
    const unit = (a: Pt, b: Pt): Pt => {
      const len = Math.hypot(b[0] - a[0], b[1] - a[1]);
      return [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
    };
    const [u, v] = [unit(c, p), unit(c, n)];
    const radius = Math.min(r, Math.hypot(p[0] - c[0], p[1] - c[1]) / 2, Math.hypot(n[0] - c[0], n[1] - c[1]) / 2);
    d += ` L${c[0] + u[0] * radius} ${c[1] + u[1] * radius} Q${c[0]} ${c[1]} ${c[0] + v[0] * radius} ${c[1] + v[1] * radius}`;
  }
  const last = pts[pts.length - 1];
  return `${d} L${last[0]} ${last[1]}`;
};
