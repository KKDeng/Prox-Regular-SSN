function [f, g, mu, xrms, yrms] = GPE_FP2d_Func(X, data)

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

g = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
  - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
         - bsxfun(@times,y,ifft(lamXsx,[],1)));
g = g(:) + VX + abs(X).^2.*X*beta/h;

if nargout<3, return; end

% Chemical Potential
% mu = f + (|Phi|^4,1)*beta/2
%    = f + <|X|^4,1>*beta/2/h
mu = f + sum(abs(X).^4)*beta/2/h;

% Root Mean Square
% rms = sqrt(x^2*|Phi|^2,1)
%     = sqrt<x^2*|X|^2,1>
x = data.x(1:end-1);
y = data.y(1:end-1);
[x,y] = ndgrid(x,y);
x = x(:);
y = y(:);
xrms = sqrt(sum(x.^2.*abs(X).^2));
yrms = sqrt(sum(y.^2.*abs(X).^2));
