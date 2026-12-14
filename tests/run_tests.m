function run_tests()
addpath(fullfile(fileparts(mfilename('fullpath')),'..','solver'));
[k,s] = power_update(1,[1 2],[2 3],[1 1]);
assert(abs(k-5/3)<1e-14 && abs(s-.6)<1e-14);
% A void transports an imposed source linearly, including the cell mean.
c = slab_coefficients([.5;.25],[0;2],.5);
assert(c.atten(1)==1 && c.meanSource(1)==.5);
assert(abs(c.atten(2)-exp(-1))<1e-14);
mesh = slab_mesh([.4 .6],[3 5],[1 2]);
p = slab_options(); p.azimuths = 8; p.eigen = false; p.initial = 0;
p.total = [0;1]; p.external = [1;0]; p.scatter = [0;0];
p.chi = [0;0]; p.nuF = [0;0];
r = solve_moc(mesh,p);
assert(r.converged && abs(r.balance)<1e-12);
% Group permutation must leave the eigenvalue and spatial solution invariant.
mesh = slab_mesh(1,6,1);
p.eigen = true; p.initial = 1; p.reflect = [true true];
p.total = [1 1.5]; p.nuF = [.4 .6]; p.chi = [1 0];
S = [.2 .3;.1 .4]; p.scatter = reshape(S,1,2,2);
reference = p.nuF*((diag(p.total)-S')\p.chi');
a = solve_moc(mesh,p);
assert(a.converged && abs(a.k-reference)<1e-7 && abs(a.balance)<1e-7);
p.total = fliplr(p.total); p.nuF = fliplr(p.nuF); p.chi = fliplr(p.chi);
p.scatter = p.scatter(:,[2 1],[2 1]); p.singleSweep = false;
b = solve_moc(mesh,p);
assert(b.converged && abs(a.k-b.k)<1e-7);
assert(max(max(abs(a.phi-fliplr(b.phi))))<1e-6);
p.maxInner = 1;
r = solve_moc(mesh,p); assert(~r.converged);
fprintf('1D MOC checks passed.\n');
end
