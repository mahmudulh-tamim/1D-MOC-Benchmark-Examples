function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
% Two half-slabs surrounded by water. Both exterior faces reflect.
halfFuel = .341011; water = .751023;
mesh = slab_mesh([water halfFuel halfFuel water],100*ones(4,1),[2 1 1 2]);
mesh.x = mesh.x-halfFuel-water;
p.total = [.650917 2.138; 1.331518007 4.3735];
p.nuF = [1.004*.61475 2.5*.045704;0 0]; p.chi = [1 0;0 0];
p.scatter(:,:,1) = [0 0;1.226381244 0];
p.scatter(:,:,2) = [.0342008 2.0688; .104639534 4.3547];
p.reflect = [true true];
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
