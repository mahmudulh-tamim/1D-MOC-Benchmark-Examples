function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
p = slab_options();
mesh = slab_mesh(2,100,1);
p.reflect = [true true];
p.total = [.24 .975 3.1];
p.nuF = [3*.006 2.5*.06 2*.9];
p.chi = [.96 .04 0];
% Rows give the incoming groups.
S = [.024 .171 .033; 0 .6 .275; 0 0 2];
% A second copy of the three groups in reverse order.
p.total = [p.total fliplr(p.total)];
p.nuF = [p.nuF fliplr(p.nuF)];
p.chi = [p.chi fliplr(p.chi)]/2;
S = blkdiag(S,rot90(S,2));
p.scatter = reshape(S,1,6,6);
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
