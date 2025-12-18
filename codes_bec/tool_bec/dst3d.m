function b=dst3d(a,n,dim)
%DST    Discrete sine transform.
%
%       Y = DST(X) returns the discrete sine transform of X.
%       The vector Y is the same size as X and contains the
%       discrete sine transform coefficients.
%
%       Y = DST(X,N) pads or truncates the vector X to length N
%       before transforming.
%
%       If X is a matrix, the DST operation is applied to each
%       column. This transform can be inverted using IDST.
%
%       See also: FFT, IFFT, IDST.

%       A. Nordmark 10-25-94.
%       Copyright 1994-2011 The MathWorks, Inc.
%       $Revision: 1.8.4.3 $  $Date: 2012/08/21 01:10:52 $


% narginchk(1,2);

narginchk(1,3);

% if min(size(a))==1
%     if size(a,2)>1
%         do_trans = 1;
%     else
%         do_trans = 0;
%     end
%     a = a(:);
% else
%     do_trans = 0;
% end
% if nargin==1,
%   n = size(a,1);
% end
% m = size(a,2);

if nargin<3, dim=1; end
if nargin<2, n=[]; end

if dim==2
    perm = [2 1 3];
    a = permute(a,perm);
end
if dim==3
    perm = [3 2 1];
    a = permute(a,perm);
end

% Pad or truncate a if necessary
% if size(a,1)<n,
%   aa = zeros(n,m);
%   aa(1:size(a,1),:) = a;
% else
%   aa = a(1:n,:);
% end

[m1,m2,m3] = size(a);
if isempty(n), n=m1; end
if m1<n
    aa = zeros(n,m2,m3);
    aa(1:m1,:,:) = a;
else
    aa = a(1:n,:,:);
end

% y=zeros(2*(n+1),m);
% y(2:n+1,:)=aa;
% y(n+3:2*(n+1),:)=-flipud(aa);
% yy=fft(y);
% b=yy(2:n+1,:)/(-2*sqrt(-1));

y = zeros(2*(n+1),m2,m3);
y(2:n+1,:,:) = aa;
y(n+3:2*(n+1),:,:) = -flipdim(aa,1);
yy = fft(y);
b = yy(2:n+1,:,:)/(-2i);

if isreal(a), b = real(b); end
% if do_trans, b = b.'; end

if dim==2 || dim==3
    b = ipermute(b,perm);
end
