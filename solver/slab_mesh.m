function mesh = slab_mesh(width,count,material)
% Repeat a region's material number and cell width for each of its cells.
assert(numel(width)==numel(count) && numel(count)==numel(material));
assert(all(width>0) && all(count>=1 & count==floor(count)));
mesh.dx = repelem(width(:)./count(:),count(:));
mesh.material = repelem(material(:),count(:));
mesh.dx = mesh.dx(:); mesh.material = mesh.material(:);
mesh.x = cumsum(mesh.dx)-mesh.dx/2;
end
