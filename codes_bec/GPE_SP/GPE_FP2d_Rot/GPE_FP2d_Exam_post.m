function [f,mu,xrms,yrms,Phi,data,out,X] = GPE_FP2d_Exam_post(X, data, solver, opts)

% OptM solve
ts = tic;
[X, ~, out]= feval(solver, X, @GPE_FP2d_Func, opts, data);
tsolve = toc(ts);

feasi = norm(sqrt(dot(X,X,1))-1);
fprintf('LSGBB: f: %14.13e, cpu: %.4f, iter: %d, nfe: %d, ||Hx||: %3.2e, feasi: %e\n', out.fval, tsolve, out.iter, out.nfe, out.nrmG, feasi);
out.tsolve = tsolve;

% Print Energy and Chemical Potential
[f,~,mu,xrms,yrms] = GPE_FP2d_Func(X,data);
Nx = data.Nx;
Ny = data.Ny;
h = data.dx*data.dy;
Phi = zeros(Nx,Ny);
Phi(1:end-1,1:end-1) = reshape(X/sqrt(h),Nx-1,Ny-1);
fprintf('Beta = %.8f\nOmega = %.8f\nInit = ''%s''\n',data.beta,data.Omega,data.init);
fprintf('Maximum_Value_Square = %.8f\n',max(abs(Phi(:)).^2));
fprintf('Energy = %.8f\nChemical_Potential = %.8f\n',f,mu);
fprintf('Xrms = %.8f\nYrms = %.8f\n\n',xrms,yrms);

% % Plot eigenfunction
% figure(1);
% [x,y] = ndgrid(data.x,data.y);
% surf(x,y,abs(Phi).^2,'linestyle','none');
% view(2); colorbar;
% axis image;
