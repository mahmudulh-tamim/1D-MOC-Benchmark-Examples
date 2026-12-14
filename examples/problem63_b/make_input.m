function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
% Two half-slabs surrounded by water. Both exterior faces reflect.
halfFuel = .0329074; water = 9.034787;
mesh = slab_mesh([water halfFuel halfFuel water],100*ones(4,1),[2 1 1 2]);
mesh.x = mesh.x-halfFuel-water;
p.total = [.650917 2.138; .110683291 .36355];
p.nuF = [1.004*.61475 2.5*.045704;0 0]; p.chi = [1 0;0 0];
p.scatter(:,:,1) = [0 0;.109674215 0];
p.scatter(:,:,2) = [.0342008 2.0688; .001000596 .36339];
p.reflect = [true true];
% Nearly conservative water makes unaccelerated source iteration slow.
p.maxOuter = 30000;
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
