function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
% Each region spans one mean free path in its material.
p.total = [.371;.415;.371]; % reflector, fuel, absorber
p.scatter = [.334;.334;.037]; p.nuF = [0;.178;0];
p.chi = [0;1;0];
regions = [1 2 1 2 1 2 1];
regions(5) = 3;
mesh = slab_mesh(1./p.total(regions),125*ones(7,1),regions);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
