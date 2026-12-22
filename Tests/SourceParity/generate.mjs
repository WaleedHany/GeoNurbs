// Regenerate fixtures from the user's original TypeScript implementations.
import { createRequire } from 'node:module';
import { writeFileSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { pathToFileURL, fileURLToPath } from 'node:url';
import { join } from 'node:path';
const source = process.argv[2];
if (!source) throw new Error('Pass the original GeometryViewer source directory as the first argument.');
const require = createRequire(source + '/package.json');
const esbuild = require('esbuild');
const output = join(tmpdir(), 'geometry-source-parity.mjs');
await esbuild.build({ stdin: { contents: `
export { default as Vector } from './src/Application/Geometry/Vector3D';
export { default as Arc } from './src/Application/Geometry/Curves/SplineCurves/CircularArc';
export { default as Curve } from './src/Application/Geometry/Curves/SplineCurves/NURBSCurve';
export { default as Sweep } from './src/Application/Geometry/Surfaces/SweptSurface';
export { default as Catmull } from './src/Application/Geometry/Curves/BezierCurves/CatmullRomInterpolationCurve';
`, resolveDir: source, loader: 'ts' }, bundle: true, platform: 'node', format: 'esm', outfile: output,
  plugins: [{ name: 'defer-unused-split-factory', setup(build) {
    // The TS base imports its own subclass solely for SplitCurve. Defer that
    // factory for Node's module loading; arc/sweep numerical code is untouched.
    build.onLoad({ filter: /NURBSCurveBase\.ts$/ }, args => ({ contents:
      readFileSync(args.path,'utf8').replace(/import NURBSCurve from [^\r\n]+/,
        'const NURBSCurve = function(...args) { return new globalThis.__parityCurve(...args) }'),
      loader:'ts', resolveDir:source+'/src/Application/Geometry/Curves/SplineCurves' }));
    build.onLoad({ filter: /NURBSSurfaceBase\.ts$/ }, args => ({ contents:
      readFileSync(args.path,'utf8').replace(/import NURBSsurface from [^\r\n]+/,
        'const NURBSsurface = function() { throw new Error("Unused split factory") }'),
      loader:'ts', resolveDir:source+'/src/Application/Geometry/Surfaces' }));
    build.onLoad({ filter: /SurfaceBase\.ts$/ }, args => ({ contents:
      readFileSync(args.path,'utf8').replace(/import Viewer from [^\r\n]+/, 'const Viewer = undefined'),
      loader:'ts', resolveDir:source+'/src/Application/Geometry/Surfaces' }));
  }}] });
const { Vector, Arc, Curve, Sweep, Catmull } = await import(pathToFileURL(output));
globalThis.__parityCurve = Curve;
const vector = p => new Vector(...p);
const xyz = p => [p.x, p.y, p.z];
const arcInputs = [
  [[0,0,0],[10,0,0],[0,10,0],0,Math.PI/2],
  [[3,2,1],[10,4,3],[2,8,5],.2,2.1],
  [[0,0,0],[10,0,0],[0,10,0],0,Math.PI*2]
];
const times = [0,.1,.25,.5,.75,.9,1];
const arcs = arcInputs.map(input => {
  const arc = new Arc(...input.slice(0,3).map(vector), ...input.slice(3));
  return { input, controlPoints: arc.controlPoints.map(xyz), knots: arc.knots, weights: arc.weights,
    samples: times.map(t => xyz(arc.evaluate(t))) };
});
const section = [[0,0,0],[0,1,0],[0,2,1],[0,3,0]];
const path = [[3,1,0],[4,3,0],[6,3,1],[7,1,0]];
const sweep = new Sweep(new Curve(section.map(vector),3), new Curve(path.map(vector),3));
const catmullPoints = [[0,0,0],[1,0,0],[1,4,0],[10,4,0],[10,5,0],[20,12,2]];
const catmull = new Catmull(catmullPoints.map(vector));
writeFileSync(fileURLToPath(new URL('./original.json', import.meta.url)), JSON.stringify({ times, arcs,
  catmull: { points: catmullPoints, segmentControls: catmull.curves.map(c => c.controlPoints.map(xyz)), samples: times.map(t => xyz(catmull.evaluate(t))) },
  sweep: { section, path, controlPoints: sweep.controlPoints.map(row => row.map(xyz)), knotsU: sweep.knotsU,
    knotsV: sweep.knotsV, samples: times.map(u => times.map(v => xyz(sweep.evaluate(u,v)))) } }, null, 2));
