function [phi,boundary,leak] = transport_sweep(S,c,mu,w,reflect,previous,trace)
% Sweep all positive ordinates together, then all negative ordinates.
% Each row of the boundary array holds the incoming values on one face.
n = numel(S);
phi = zeros(n,1); boundary = zeros(size(previous)); leak = 0;
for side = 1:2
    if side==1, order = 1:n; else, order = n:-1:1; end
    incoming = previous(side,:);
    for i = order
        outgoing = c.atten(i,:).*incoming+c.outSource(i,:)*S(i);
        average = c.meanIn(i,:).*incoming+c.meanSource(i,:)*S(i);
        phi(i) = phi(i)+average*w;
        if trace && i==order(1)
            fprintf('side %d cell %d Q %.7g in %.7g out %.7g\n', ...
                side,i,S(i),incoming(1),outgoing(1));
        end
        incoming = outgoing;
    end
    face = 3-side;
    if reflect(face)
        boundary(face,:) = outgoing;
    else
        leak = leak+(outgoing.*mu)*w;
    end
end
end
