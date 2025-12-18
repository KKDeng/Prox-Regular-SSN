function [f, g, mu, xrms, yrms] = GPE_FD2d_Func_chk(X, data)

% transform X to FD2d format
X = reshape(X,data.Nx-1,data.Ny-1);
X = X(2:end,2:end);
X = X(:);

% transform data to FD2d format and get data.D, data.Lz
data = GPE_FD2d_Data(data);

% ---- unchanged below ----
beta = data.beta;
Omega = data.Omega;
h = data.dx*data.dy;
V = data.V;

% Energy Function and Gradient in 1d
% f = E(Phi)
%   = (Phi,(D-Omega*Lz)*Phi) + (Phi,V*Phi) + (|Phi|^4,1)*beta/2
% 
% Let Phi = X/sqrt(h), then
% f = E(X)
%   = <X,(D-Omega*Lz)*X> + <X,V*X> + <|X|^4,1>*beta/2/h
% g = grad E(X)
%   = (D-Omega*Lz)*X + V*X + |X|^2*X*beta/h
% 
D = data.D;
Lz = data.Lz;

g = (D-Omega*Lz)*X + V.*X;
f = X'*g + sum(abs(X).^4)*beta/2/h;
f = real(f);
g = g + abs(X).^2.*X*beta/h;

if nargout<3, return; end

% Chemical Potential
% mu = f + (|Phi|^4,1)*beta/2
%    = f + <|X|^4,1>*beta/2/h
mu = f + sum(abs(X).^4)*beta/2/h;

% Root Mean Square
% rms = sqrt(x^2*|Phi|^2,1)
%     = sqrt<x^2*|X|^2,1>
x = data.x(2:end-1);
y = data.y(2:end-1);
[x,y] = ndgrid(x,y);
x = x(:);
y = y(:);
xrms = sqrt(sum(x.^2.*abs(X).^2));
yrms = sqrt(sum(y.^2.*abs(X).^2));
