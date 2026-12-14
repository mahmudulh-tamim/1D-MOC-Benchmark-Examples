function result = solve_moc(mesh,p)
% Material tables have one row per material. The final two scattering
% indices denote the incoming group and the outgoing group, respectively.
[mu,w] = slab_angles(p);
id = mesh.material; n = numel(id); G = size(p.total,2);
total = p.total(id,:); nuF = p.nuF(id,:); chi = p.chi(id,:);
scatter = p.scatter(id,:,:);
assert(all(total(:)>=0) && all(scatter(:)>=0) && all(mesh.dx>0));
assert(isequal(size(total),size(nuF),size(chi)) && size(scatter,2)==G && size(scatter,3)==G);
assert(p.maxOuter>=1 && p.maxInner>=1 && p.tol>0 && p.absTol>0);
coeff = cell(G,1);
for g = 1:G
    coeff{g} = slab_coefficients(mesh.dx,total(:,g),mu);
end
phi = ones(n,G).*p.initial;
boundary = zeros(2,numel(mu),G);
k = 1; sweeps = 0; converged = false; reason = 'outer iteration limit';
for outer = 1:p.maxOuter
    old = phi; oldK = k; oldBoundary = boundary;
    if p.eigen
        fixed = chi.*sum(nuF.*old,2)/k;
    else
        fixed = p.external(id,:);
    end
    for inner = 1:p.maxInner
        prev = phi; prevBoundary = boundary;
        leak = zeros(1,G);
        for g = 1:G
            S = fixed(:,g)+sum(scatter(:,:,g).*prev,2);
            if p.trace, fprintf('outer %d inner %d group %d\n',outer,inner,g); end
            [phi(:,g),boundary(:,:,g),leak(g)] = transport_sweep( ...
                S,coeff{g},mu,w,p.reflect,prevBoundary(:,:,g),p.trace);
        end
        sweeps = sweeps+1;
        done = settled(phi,prev,boundary,prevBoundary,p);
        if done || (p.eigen && p.singleSweep), break; end
    end
    if ~done && ~(p.eigen && p.singleSweep)
        reason = 'source iteration limit'; break
    end
    if ~p.eigen, converged = true; reason = 'fixed source'; break; end
    [k,scale] = power_update(k,old,phi,mesh.dx.*nuF);
    phi = phi*scale; boundary = boundary.*scale; leak = leak*scale;
    if p.verbose, fprintf('%5d k %.10f\n',outer,k); end
    if abs(k-oldK)<=p.absTol+p.tol*abs(k) && settled(phi,old,boundary,oldBoundary,p)
        converged = true; reason = 'eigenvalue and fields'; break
    end
end
if p.eigen
    source = sum(nuF.*phi,2)/k;
else
    source = sum(fixed,2);
end
removal = sum((total-sum(scatter,3)).*phi,2);
result.balance = sum(mesh.dx.*(source-removal))-sum(leak);
result.leakage = leak; result.phi = phi; result.k = k;
if ~p.eigen, result.k = []; end
result.iterations = outer; result.sweeps = sweeps;
result.converged = converged; result.reason = reason;
end

function ok = settled(phi,prev,boundary,old,p)
assert(all(isfinite(phi(:))) && all(isfinite(boundary(:))),'Nonfinite flux.');
% Every group must pass, even when one group is identically zero.
ok = true;
for g = 1:size(phi,2)
    a = boundary(:,:,g); b = old(:,:,g);
    ok = ok && max(abs(phi(:,g)-prev(:,g)))<=p.absTol+p.tol*max(abs(phi(:,g))) ...
        && max(abs(a(:)-b(:)))<=p.absTol+p.tol*max(abs(a(:)));
end
end
