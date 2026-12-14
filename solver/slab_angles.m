function [mu,w] = slab_angles(p)
% A pair of opposite directions shares one positive magnitude.
assert(mod(p.azimuths,4)==0 && p.azimuths>=4);
theta = ((1:p.azimuths/4)-.5)*2*pi/p.azimuths;
mu = p.polar(:)*cos(theta);
w = p.weight(:)*ones(size(theta))/(2*numel(theta));
mu = mu(:)'; w = w(:);
assert(all(mu>0 & mu<=1) && all(w>0) && abs(2*sum(w)-1)<1e-12);
end
