function coeff = slab_coefficients(dx,total,mu)
% Exact integrals for a constant source, including a source in a void.
L = dx(:)./mu;
t = total(:).*L;
a = exp(-t);
small = t<1e-4;
z = t(small); t(small) = 1;
b = -expm1(-t)./t;
c = (1-b)./t;
b(small) = 1-z/2+z.^2/6-z.^3/24;
c(small) = 1/2-z/6+z.^2/24-z.^3/120;
coeff.atten = a;
coeff.meanIn = b;
coeff.outSource = L.*b;
coeff.meanSource = L.*c;
end
