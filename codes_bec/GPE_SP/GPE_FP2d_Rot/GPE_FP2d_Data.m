function data = GPE_FP2d_Data(data)

if ~isfield(data,'beta'),    data.beta = 0; end
if ~isfield(data,'Omega'),   data.Omega = 0; end
if ~isfield(data,'init'),    data.init = 'Gaussian'; end
if ~isfield(data,'xmin'),    data.xmin = -16; end
if ~isfield(data,'xmax'),    data.xmax = 16; end
if ~isfield(data,'ymin'),    data.ymin = -16; end
if ~isfield(data,'ymax'),    data.ymax = 16; end
if ~isfield(data,'Nx'),      data.Nx = 2^8+1; end
if ~isfield(data,'Ny'),      data.Ny = 2^8+1; end
if ~isfield(data,'gamma_x'), data.gamma_x = 1; end
if ~isfield(data,'gamma_y'), data.gamma_y = 1; end

% Computational domain
data.dx = (data.xmax-data.xmin)/(data.Nx-1);
data.dy = (data.ymax-data.ymin)/(data.Ny-1);
data.x = (data.xmin:data.dx:data.xmax)';
data.y = (data.ymin:data.dy:data.ymax)';

% Potential function
x = data.x(1:end-1); % periodic setting
y = data.y(1:end-1);
[x,y] = ndgrid(x,y);
data.V = data.Potential(x,y);
data.V = data.V(:);
