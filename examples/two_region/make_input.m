function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
mesh = slab_mesh([1 1],[100 100],[1 2]);
p.total = [1;1]; p.scatter = [.7;.5];
p.nuF = [.8;0]; p.chi = [1;0];
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
