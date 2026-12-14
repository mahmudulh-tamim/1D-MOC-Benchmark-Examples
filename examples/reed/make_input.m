function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
% Region 3 is a true void, with reflection at the left face only.
mesh = slab_mesh([2 1 2 1 2],[200 100 200 100 200],1:5);
p.total = [50;5;0;1;1];
p.scatter = [0;0;0;.9;.9];
p.external = [40;0;0;1;0];
p.nuF = zeros(5,1); p.chi = zeros(5,1);
p.reflect = [true false]; p.eigen = false; p.initial = 0;
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
