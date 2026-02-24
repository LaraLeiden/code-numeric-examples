% numerically computes the (stable, negative speed) travelling front for the constant coefficient
% model (delta=0), using two stages.
% first an approximation using the singular limit epsilon=0 is computed. 
% the initial approximation is then refined by taking the output of the
% first step as an initial condition and simulating the PDE.

function g=const_coeff_front(alpha0,gamma0,hat_tau0,epsilon0,center,x)

global alpha;
global gamma;
global hat_tau;
global epsilon;
global c0;
global ul;
global ur;

alpha = alpha0;
gamma=gamma0;
hat_tau=hat_tau0;
epsilon=epsilon0;

r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);
c0= r(2);


% enlarge spatial grid at tails
xl=min(x);
xr=max(x);
step=0.2;
buffer=5;
x0= [ xl-buffer:step:xl-step  x xr+step:step:xr+buffer ];

S=2;
Nt=3;
t = linspace(0,S,Nt);

% compute background states
% (background solutions stop to exist when imaginary parts of these roots
% (ul or ur) become nonzero
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );

ul= min(r);
ur=max(r);


xl = min(x);
xr= max(x);

V0 =  V0_init(xl,xr,center);

F = @(x) [ul+ (x>center)*(ur-ul); ppval(V0,x)];

%figure()
%hold all
%plot(x,F(x))
%plot(x, ul+ (x>center)*(ur-ul))
%plot(x, ppval(V0,x))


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

% initial condition (V-component) based on the singular limit
% approximation,
% i.e. computing the profile of V for epsilon=0.
function V0 = V0_init(xl,xr,center)
global ul;
global ur;
global c0;
global hat_tau;


lambda_plus= -c0*hat_tau/2+ sqrt(c0^2*hat_tau^2/4 +1);
lambda_min = -c0*hat_tau/2- sqrt(c0^2*hat_tau^2/4 +1);

B= lambda_plus/(lambda_plus-lambda_min)*(ul-ur);
A= lambda_min/lambda_plus*B;


x1=xl:0.01:center;
x2= (center+0.01):0.01:xr;


v1= ul + A*exp(lambda_plus*x1);
v2 = ur + B*exp(lambda_min*x2);

V0 = makima([x1 x2], [v1 v2]);

% p0 =1/2*sqrt(2);
% v0= c0*hat_tau/sqrt(4+c0^2*hat_tau^2) 

%q0= (-c0*hat_tau/2+ sqrt(c0^2*hat_tau^2/4 +1))*(v0+1)
%q0= (-c0*hat_tau/2- sqrt(c0^2*hat_tau^2/4 +1))*(v0-1)



end

