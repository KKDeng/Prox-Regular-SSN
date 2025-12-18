function [X,out] = bec(X0, n, Omega, beta,  data, opts)

seed = 2012345;
fprintf('seed: %d\n', seed);
if exist('RandStream','file')
    RandStream.setGlobalStream(RandStream('mt19937ar','seed',seed));
else
    randrot('state',seed); randn('state',seed^2);
end

% Grassmann manifold description
%     Gr = grassmannfactory(n, k);
Gr = spherecomplexfactory(n,1);
problem.M = Gr;

% Cost function evaluation
problem.cost =  @cost;

% Euclidean gradient evaluation
% Note: Manopt automatically converts it to the Riemannian counterpart.
problem.egrad = @egrad;

% Euclidean Hessian evaluation
% Note: Manopt automatically converts it to the Riemannian counterpart.
problem.ehess = @ehess;


% Check whether gradient and Hessian computations are correct.
% checkgradient(problem);
% pause;
% checkhessian(problem);
% pause;

opts.stopfun = @stopfun;

[X,~,out] = trustregions(problem, X0, opts);

    function f = cost(X)
        
        beta = data.beta;
        Omega = data.Omega;
        h = data.dx*data.dy;
        V = data.V;
        
        % Energy Function and Gradient in 1d
        % f = E(Phi)
        %   = (Phi,-Lap/2*Phi) + (Phi,V*Phi) + (|Phi|^4,1)*beta/2
        %     - (Phi,Lz*Phi)*Omega
        %
        % Let Phi = X/sqrt(h), then
        % f = E(X)
        %   = <X,-Lap/2*X> + <X,V*X> + <|X|^4,1>*beta/2/h
        %     - Omega*<X,Lz*X>
        %   = <Xs,lam2*Xs>/N + <X,V*X> + <|X|^4,1>*beta/2/h
        %     - Omega*[x*<Xsy,lamy*Xsy>/Ny - y*<Xsx,lamx*Xsx>/Nx]
        % g = G(X)
        %   = ifft(lam2*Xs) + V*X + |X|^2*X
        %     - Omega*[x*ifft(lamy*Xsy) - y*ifft(lamx*Xsx)]
        %
        
        Nx = data.Nx-1;
        Ny = data.Ny-1;
        Lx = data.xmax-data.xmin;
        Ly = data.ymax-data.ymin;
        
        x = data.x(1:end-1);
        y = data.y(1:end-1).';
        lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
        lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
        
        Xmat = reshape(X,Nx,Ny);
        Xsx = fft(Xmat,[],1);
        Xsy = fft(Xmat,[],2);
        
        lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
        lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
        lamXsx = bsxfun(@times,lamx,Xsx);
        lamXsy = bsxfun(@times,lamy,Xsy);
        VX = V.*X;
        
        f = sum(dot(Xsx,lam2Xsx,1))/Nx ...
            + sum(dot(Xsy,lam2Xsy,2))/Ny ...
            + X'*VX + sum(abs(X).^4)*beta/2/h ...
            - Omega*(sum(x.*dot(Xsy,lamXsy,2))/Ny...
            - sum(y.*dot(Xsx,lamXsx,1))/Nx);
        f = real(f);
        
    end

    function g = egrad(X)
        
        h = data.dx*data.dy;
        V = data.V;
        
        % Energy Function and Gradient in 1d
        % f = E(Phi)
        %   = (Phi,-Lap/2*Phi) + (Phi,V*Phi) + (|Phi|^4,1)*beta/2
        %     - (Phi,Lz*Phi)*Omega
        %
        % Let Phi = X/sqrt(h), then
        % f = E(X)
        %   = <X,-Lap/2*X> + <X,V*X> + <|X|^4,1>*beta/2/h
        %     - Omega*<X,Lz*X>
        %   = <Xs,lam2*Xs>/N + <X,V*X> + <|X|^4,1>*beta/2/h
        %     - Omega*[x*<Xsy,lamy*Xsy>/Ny - y*<Xsx,lamx*Xsx>/Nx]
        % g = G(X)
        %   = ifft(lam2*Xs) + V*X + |X|^2*X
        %     - Omega*[x*ifft(lamy*Xsy) - y*ifft(lamx*Xsx)]
        %
        
        Nx = data.Nx-1;
        Ny = data.Ny-1;
        Lx = data.xmax-data.xmin;
        Ly = data.ymax-data.ymin;
        
        x = data.x(1:end-1);
        y = data.y(1:end-1).';
        lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
        lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
        
        Xmat = reshape(X,Nx,Ny);
        Xsx = fft(Xmat,[],1);
        Xsy = fft(Xmat,[],2);
        
        lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
        lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
        lamXsx = bsxfun(@times,lamx,Xsx);
        lamXsy = bsxfun(@times,lamy,Xsy);
        VX = V.*X;
        
        g = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
            - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
            - bsxfun(@times,y,ifft(lamXsx,[],1)));
        g = 2*(g(:) + VX) + abs(X).^2.*X*(2*beta/h);
        
        
    end

    function [hU, store] = ehess(X, U, store)
        
        if nargin < 3
            store = [];
        end
        
        if ~isfield(store,'ready')
            store.ready = 1;
            store.XSP = abs(X).^2;            
        end
        
        V = data.V;
        h = data.dx*data.dy;
        
        XP = X;
        
        Nx = data.Nx-1;
        Ny = data.Ny-1;
        Lx = data.xmax-data.xmin;
        Ly = data.ymax-data.ymin;
        
        x = data.x(1:end-1);
        y = data.y(1:end-1).';
        
        
        lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
        lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
        
        Xmat = reshape(U,Nx,Ny);
        Xsx = fft(Xmat,[],1);
        Xsy = fft(Xmat,[],2);
        
        lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
        lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
        lamXsx = bsxfun(@times,lamx,Xsx);
        lamXsy = bsxfun(@times,lamy,Xsy);
        VU = V.*U;
        
        
        XSP = store.XSP;
        XtU = real((conj(XP).*U));
        
        hU = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
            - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
            - bsxfun(@times,y,ifft(lamXsx,[],1)));
        % g = g(:) + VX + abs(X).^2.*X*beta/h;
        hU = hU(:) + VU;
        
        hU = 2*hU + (XSP.*U + 2*XtU.*XP)*(2*beta/h);
    end


    function userstop = stopfun(problem, x, info, last)
        stats = info(last);
        userstop = 0;
        if isfield(stats, 'xdiff') && isfield(opts, 'xtol') && ...
                stats.xdiff <= opts.xtol
            % reason = sprintf('Tolerance between two iteration points reached; options.xtol = %g.', opts.xtol);            
            userstop = 1;
        end
        if isfield(stats, 'FDiff') && isfield(opts, 'ftol') && ...
                stats.FDiff <= opts.ftol
            % reason = sprintf('Tolerance between two iteration points reached; options.xtol = %g.', opts.xtol);            
            userstop = 2;
        end
        
    end
        


end

