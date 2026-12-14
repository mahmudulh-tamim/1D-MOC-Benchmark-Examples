function p = slab_options()
% Collapse the equivalent azimuths of the original product rule.
p.azimuths = 128;
p.polar = [.932954 .537707 .166648];
p.weight = [.670148 .283619 .046233];
p.reflect = [false false];
p.initial = 1;
p.eigen = true;
p.singleSweep = true;
p.maxOuter = 3000; p.maxInner = 3000;
p.absTol = 1e-10; p.tol = 1e-8;
p.verbose = false; p.trace = false;
end
