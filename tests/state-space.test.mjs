import test from 'node:test';
import assert from 'node:assert/strict';
import * as s from '../web/state-space.mjs';

test('canonical second-order model is controllable and observable',()=>{
 const m=s.stateSpaceModel([[0,1],[-4,-3]],[[0],[1]],[[1,0]]);
 assert.deepEqual(s.controllabilityMatrix(m),[[0,1],[1,-3]]);
 assert.deepEqual(s.observabilityMatrix(m),[[1,0],[0,1]]);
 const r=s.structuralAnalysis(m);assert.equal(r.controllable,true);assert.equal(r.observable,true);
 assert.equal(r.controllability_rank,2);assert.equal(r.observability_rank,2);
});
test('rank tests expose inaccessible and unobservable states',()=>{
 const a=s.stateSpaceModel([[0,0],[0,-2]],[[0],[1]],[[1,0]]);
 assert.equal(s.structuralAnalysis(a).controllable,false);
 assert.equal(s.structuralAnalysis(a).observable,false);
 const b=s.stateSpaceModel([[0,0],[0,-2]],[[1],[0]],[[1,0]]);
 assert.equal(s.structuralAnalysis(b).controllable,false);
 assert.equal(s.structuralAnalysis(b).observable,false);
});
test('single-state model and invalid dimensions',()=>{
 assert.equal(s.structuralAnalysis(s.stateSpaceModel([[-2]],[[1]],[[3]],4)).controllable,true);
 assert.throws(()=>s.stateSpaceModel([[1,2]],[[1]],[[1]]));
 assert.throws(()=>s.stateSpaceModel([[1]],[[1,2]],[[1]]));
 assert.throws(()=>s.matrixRank([[1]],0));
});
