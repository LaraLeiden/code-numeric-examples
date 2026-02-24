% simulate travelling front in absense of inhomogeneity f_2
function g=const_coeff_front(alpha0,gamma0,hat_tau0,epsilon0,center,x)

global alpha;
global gamma;
global hat_tau;
global epsilon;

alpha = alpha0;
gamma=gamma0;
hat_tau=hat_tau0;
epsilon=epsilon0;

% enlarge spatial grid at tails
xl=min(x);
xr=max(x);
step=0.2;
buffer=5;
x0= [ xl-buffer:step:xl-step  x xr+step:step:xr+buffer ];


T=500;
S=T*epsilon^2;
Nt=5;
t = linspace(0,S,Nt);

% compute background states
% (background solutions stop to exist when imaginary parts of these roots
% (ul or ur) become nonzero
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);


% define a rough front like intial condition
% parameters controling center and steepness of u,v components of initial
% condition (front)
b1=10;
b2=1;
F=@(x) [ul+(ur-ul)*smoothstep(center-b1*epsilon,center+b1*epsilon,x) ; ul+ (ur-ul)*smoothstep(center-b2,center+b2,x) ];
m=0;

sol=pdepe(m,@pdefun0, F, @bcfun,x0,t);
u_1= sol(:,:,1);
v_1= sol(:,:,2);

[m0,I]= min((u_1.^2)');
row = 1:size(u_1,1);
col = I;
new_center=x0(col(end));

% new_center-center: distance travelled during simulation
ppu=makima(x0+center-new_center, u_1(end,:));
ppv=makima(x0+center-new_center, v_1(end,:));

g = @(x) [ppval(ppu,x); ppval(ppv,x)];

%sol=pdepe(m,@pdefun0, F, @bcfun,x,t);
%u_1= sol(:,:,1);
%v_1= sol(:,:,2);

end

% constant coefficient case
function [c,f,s] = pdefun0(x,t,u,dudx)
global epsilon; 
global alpha;
global gamma;
global hat_tau; 

c = [epsilon^2;hat_tau];

f = [epsilon^2;1].*dudx;

s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); u(1) - u(2)];
end

function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = [0;0]; 
ql = [1;1]; 
pr = [0;0];
qr = [1;1]; 
end



% generates a front like initial condition
function y= smoothstep(a,b,x)

    if x> b
    y=1;
    elseif x<a
        y=0;
    else
    x= (x-a)./(b-a); 
    y=  3*x.^2-2*x.^2;
    end 
end