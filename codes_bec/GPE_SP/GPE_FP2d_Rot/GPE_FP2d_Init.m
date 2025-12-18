function X0 = GPE_FP2d_Init(data)

init = data.init;
if ~ischar(init)
    X0 = init;
    return;
end

Omega = data.Omega;
gamma_x = data.gamma_x;
gamma_y = data.gamma_y;

x = data.x(1:end-1); % periodic setting
y = data.y(1:end-1);
[x,y] = ndgrid(x,y);

% Phi = 1/pi^(d/4)*(gamma_x*gamma_y)^(1/4)
%       * exp(-(gamma_x*x^2+gamma_y*y^2)/2)
X0_a = exp(-(gamma_x*x.^2+gamma_y*y.^2)/2) ...
        * (gamma_x*gamma_y)^(1/4)/sqrt(pi);
X0_b = X0_a.*(x+1i*y);
X0_b2 = X0_a.*(x-1i*y);

if strcmp(init,'a')
    X0 = X0_a;
elseif strcmp(init,'b')
    X0 = X0_b;
elseif strcmp(init,'b2')
    X0 = X0_b2;
elseif strcmp(init,'c')
    X0 = (X0_a + X0_b)/2;
elseif strcmp(init,'c2')
    X0 = (X0_a + X0_b2)/2;
elseif strcmp(init,'d')
    X0 = (1-Omega)*X0_a + Omega*X0_b;
elseif strcmp(init,'d2')
    X0 = (1-Omega)*X0_a + Omega*X0_b2;
elseif strcmp(init,'TFA')
    beta = data.beta;
    V = data.Potential(x,y);
    X0 = real(sqrt((sqrt(beta*gamma_x*gamma_y/pi) - V)/beta));
% Random Approximation
else
    X0 = rand(data.Nx-1,data.Ny-1) + 1i*rand(data.Nx-1,data.Ny-1);
end

X0 = X0(:);
X0 = X0/norm(X0);
