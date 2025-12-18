function data = GPE_FD2d_Data(data)

if ~isfield(data,'beta'),    data.beta = 0; end
if ~isfield(data,'Omega'),   data.Omega = 0; end
if ~isfield(data,'init'),    data.init = 'Gaussian'; end
if ~isfield(data,'xmin'),    data.xmin = -16; end
if ~isfield(data,'xmax'),    data.xmax = 16; end
if ~isfield(data,'ymin'),    data.ymin = -16; end
if ~isfield(data,'ymax'),    data.ymax = 16; end
if ~isfield(data,'Nx'),      data.Nx = 32*50+1; end
if ~isfield(data,'Ny'),      data.Ny = 32*50+1; end
if ~isfield(data,'gamma_x'), data.gamma_x = 1; end
if ~isfield(data,'gamma_y'), data.gamma_y = 1; end

% Computational domain
data.dx = (data.xmax-data.xmin)/(data.Nx-1);
data.dy = (data.ymax-data.ymin)/(data.Ny-1);
data.x = (data.xmin:data.dx:data.xmax)';
data.y = (data.ymin:data.dy:data.ymax)';

% Potential function
x = data.x(2:end-1);
y = data.y(2:end-1);
[x,y] = ndgrid(x,y);
data.V = data.Potential(x,y);
data.V = data.V(:);

% Laplacian matrix
% D = -Lap/2 = (Iy*Dx+Dy*Ix)/2
Nx = data.Nx-2;
Ny = data.Ny-2;
hx = data.dx;
hy = data.dy;

ex = 1/hx^2*ones(Nx,1);
ey = 1/hy^2*ones(Ny,1);
Dx = spdiags([-ex 2*ex -ex],-1:1,Nx,Nx);
Dy = spdiags([-ey 2*ey -ey],-1:1,Ny,Ny);
Ix = speye(Nx);
Iy = speye(Ny);
data.D = (kron(Iy,Dx)+kron(Dy,Ix))/2;

% Rotational matrix
% Lz = -i(x\pa_y - y\pa_x)
ex = 1/2/hx*ones(Nx,1);
ey = 1/2/hy*ones(Ny,1);
Dx = spdiags([-ex ex],[-1 1],Nx,Nx);
Dy = spdiags([-ey ey],[-1 1],Ny,Ny);
x = data.x(2:end-1);
y = data.y(2:end-1);
Ix = spdiags(x,0,Nx,Nx);
Iy = spdiags(y,0,Ny,Ny);
data.Lz = -1i*(-kron(Iy,Dx)+kron(Dy,Ix));
