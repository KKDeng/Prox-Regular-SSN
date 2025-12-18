%%% This file is an example of how to use GPELab (FFT version)

%% GROUND STATE COMPUTATION WITH A ROTATING TERM

function Energy = GPELab_Energy(X,data)
%-----------------------------------------------------------
% Setting the data
%-----------------------------------------------------------
% Debug: compare GPELab_Energy(x,varargin{1})
%                GPE_FP2d_Func(x,varargin{1})
% in iteration of OptM

Nx = data.Nx;
Ny = data.Ny;
h = data.dx*data.dy;
Phi0 = zeros(Nx,Ny);
Phi0(1:end-1,1:end-1) = reshape(X/sqrt(h),Nx-1,Ny-1);
Phi{1} = Phi0;

%% Setting the method and geometry
Computation = 'Ground';
Ncomponents = 1;
Type = 'BESP';
Deltat = 1e-2;

Stop_time = [];
Stop_crit = {'MaxNorm',1e-6};

Method = Method_Var2d(Computation, Ncomponents, Type, Deltat, Stop_time, Stop_crit);
if data.beta==300
    L = 10;
else
    L = 12;
end
xmin = -L;
xmax = L;
ymin = -L;
ymax = L;
Nx = 2^8+1;
Ny = 2^8+1;

Geometry2D = Geometry2D_Var2d(xmin,xmax,ymin,ymax,Nx,Ny);

%% Setting the physical problem
Delta = 0.5;
Beta = data.beta;
Omega = data.Omega;
Physics2D = Physics2D_Var2d(Method, Delta, Beta, Omega);
Physics2D = Dispersion_Var2d(Method, Physics2D);
Physics2D = Potential_Var2d(Method, Physics2D);
Physics2D = Nonlinearity_Var2d(Method, Physics2D);
Physics2D = Gradientx_Var2d(Method, Physics2D);
Physics2D = Gradienty_Var2d(Method, Physics2D);

%% Geometry, operators, physics and ground states initialization for FFT
FFTGeometry2D = FFTGeometry2D_Var2d(Geometry2D); % Changing the geometry for the FFT
FFTOperators2D = FFTOperators2D_Var2d(FFTGeometry2D); % Computing the derivative FFT operators
% Changing the solution for the FFT
FFTPhi{1} = Phi{1}(1:FFTGeometry2D.Ny,1:FFTGeometry2D.Nx); % Removing boundaries for the FFT
FFTPhysics2D = FFTPhysics2D_Var2d(FFTPhi, Method, Physics2D, FFTGeometry2D, FFTOperators2D); % Changing the physics for the FFT


Energy = Energy_GPE_Fourier2d(FFTPhi, Method, FFTGeometry2D, FFTPhysics2D, FFTOperators2D);
