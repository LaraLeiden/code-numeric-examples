function [x,v,q]= compute_bounded_solv3f(x,f2)

%f2=@(x)  0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
 %    + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);
global F;
F=f2;

options = optimset('TolFun', 1e-9, 'TolX', 1e-9);

vq0 = [-1.1,0];
vqopt = fminsearch(@objectivefcn,vq0,options);

v0=vqopt(1);
q0=vqopt(2);

initial= [0,v0,q0];

tspan=x;
opts = odeset('RelTol',1e-6,'AbsTol',1e-9);
[tout,stateout]= ode45(@Derivatives,[0,tspan],initial,opts);

[tout2,stateout2]= ode45(@Derivatives2,[0,tspan],initial,opts);

v = [flip(stateout2(2:end,2));  stateout(:,2)];
q= [flip(stateout2(2:end,3)); stateout(:,3)];
x=[-flip(tout2(2:end)) ; tout ];

% figure()
% hold all
% plot(x,v+1)
% plot(x,q) 
% axis([ -7, 4, -0.3, 0.5])

end

function dstatedt= Derivatives(t,state)
global F 
%F= @(x) 1+0.3*sin(x);
%dstatedt=[ 1; F(state(1))- state(2)^2 ];
%[ F(state(3));F(state(2)) -(1+ F(state(1))) ]

dstatedt=[ 1; state(3); (state(2) +(1+ F(state(1)))) ];
end

function dstatedt= Derivatives2(t,state)
global F 
%F= @(x) 1+0.3*sin(x);
%dstatedt=[ 1; F(state(1))- state(2)^2 ];
%[ F(state(3));F(state(2)) -(1+ F(state(1))) ]

dstatedt=-[ 1; state(3); (state(2) +(1+ F(state(1)))) ];
end

function e= objectivefcn(state0)

v0=state0(1);
q0=state0(2);
initial= [0,v0,q0];
tspan=[0,15];

opts = odeset('RelTol',1e-6,'AbsTol',1e-9);
%opts = odeset('AbsTol',1e-9);
[tout,stateout]= ode45(@Derivatives,tspan,initial,opts);
[tout2,stateout2]= ode45(@Derivatives2,tspan,initial,opts);
stateout;

e=abs(stateout(size(stateout,1),2)+1 )+abs(stateout(size(stateout,1),3) )+...
               + abs(stateout2(size(stateout2,1),2)+1)+abs(stateout2(size(stateout2,1),3) );
end
