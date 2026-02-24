% numeric similation of delay equation using the implicit form given by:
% alpha*V_R(z(s),s) + gamma = sqrt(2)/3 z'(s),
% hat(tau) (V_R)_s(x,s) = (V_R)_xx -V_R + (1+delta_2f_2(x))sign(x-z(s))
function delay_equation_linear_ex0v3(f2,q)
global hat_tau
global f2
global q
global alpha
global gamma

hat_tau = 1;
alpha=0.5;
gamma=0.2;

xl =-10;
xr= 25;

global z0
z0= -2.5;
r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);
global c_limit

c_limit=r(3); % speed when far away from  support of f2
% value of z' when delta_2=0. (or what z' tends to outside support of f)


tmin =0;
tmax= 23; 
Rt=30; % temporal resolution (number of simulation steps per time unit)
N= Rt*tmax;
step = tmax/(N-1);
grid=linspace(tmin, tmax, N);
grid(4,1)=0; % adding 3 more rows to store z,z',a at each gridpoint
grid(3,1)= c_limit;  % we set z(0),z'(0)= (z_0,c_limit))
grid(2,1)=z0;

%grid(1,2)-grid(1,1) -step (should be =0)


r2=3;
r3=0.3;
Nx1=50;
Nx2=100;
Nx3=600;


tic

    V0 =  V0_init(xl,xr,z0);
    g = @(x) ppval(V0,x);
   

for i=2: N
    % keep track of progress of simulation
    if mod(i,Rt)==0
        disp( num2str(i/Rt) + " : " + num2str(tmax))
    end


    s_i= grid(1,i);
    s_imin1= grid(1,i-1);
    z_imin1 =  grid(2,i-1);
    z_prime_imin1=grid(3,i-1);


    a0 =grid(4,i-1);
    L=1;
    al =  a0-L*step;
    ar =  a0 +L*step;
  

    U = @(x,t)  sign(x- z_imin1- (z_prime_imin1+al)*t );
   
    pdefun_i= @(x,t,u,dudx) pdefun(x,t,u,dudx,U(x,t));

    t=linspace(0,step,3);
    x=linspace(xl,xr,50*ceil(xr-xl));
    m=0;

    V = pdepe(m,pdefun_i,g,@bcfun,x,t);

    z_i=z_imin1+ (z_prime_imin1+al)*step;
    index = find(x> z_i,1)    ;
    Vz= V(end,index);
    error_l= alpha*Vz+gamma - sqrt(2)/3*(z_prime_imin1+al);

    tol = 0.0001;
    a=(al+ar)/2;

    while true

        U = @(x,t)  sign(x- z_imin1- (z_prime_imin1+a)*t );
        pdefun_i= @(x,t,u,dudx) pdefun(x,t,u,dudx,U(x,t));

        t=linspace(0, step,3);
        %x=linspace(xl,xr,50*ceil(xr-xl));
        x=spatialgrid(z_imin1,r2,r3,Nx1,Nx2,Nx3,xl,xr);
        m=0;
        V = pdepe(m,pdefun_i,g,@bcfun,x,t);

        z_i=z_imin1+ (z_prime_imin1+a)*step;
        index = find(x> z_i,1)    ;
        Vz= V(end,index);
        error= alpha*Vz+gamma - sqrt(2)/3*(z_prime_imin1+a);

        if abs(error)< tol
            error;
               pv= makima(x,V(end,:));
               g = @(x) ppval(pv,x);
               break
        end

        if sign(error) == sign(error_l)
            al= a;
            
            error_l=error;
        else
            ar=a;
            error_r= error;
        end


        a= (al+ar)/2;

    end

    aopt=a;

    s_i= grid(1,i);
    s_imin1= grid(1,i-1);
    grid(4,i-1)= aopt;
    grid(2,i)= z_imin1+(z_prime_imin1+aopt)*(s_i-s_imin1);
    grid(3,i)=grid(3,i-1) + aopt;

end

time=toc;


save( "delaysol_linv3" + "z0" + num2str(z0)    + "tmax" + num2str(tmax) +  ".mat", "grid" );

return
% figure()
%hold all
%plot(grid(2,:),grid(1,:))
%axis([0,tmax,0.7,1.05])

F=  figure();
hold all
plot(grid(1,:),grid(3,:))
plot( [0,tmax], [c_limit, c_limit],'k' )
axis([0,tmax,0.7,1.05])
xlabel("time $s$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )
saveas(F,[pwd + "/delayeqv3timevelocity.fig" ],'fig')
saveas(F,[pwd + "/delayeqv3timevelocity.jpg" ],'jpg')
saveas(F,[pwd + "/delayeqv3timevelocity.pdf" ],'pdf')

F=  figure();
hold all
plot(grid(2,:),grid(3,:))
plot( [z0,20], [c_limit, c_limit],'k' )
axis([z0,20,0.7,1.05])

xlabel("position $z(s)$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )
saveas(F,[pwd+ "/delayeqv3posvelocity.fig" ],'fig')
saveas(F,[pwd + "/delayeqv3posvelocity.jpg" ],'jpg')
saveas(F,[pwd + "/delayeqv3posvelocity.pdf" ],'pdf')

end

function [c,f,s] = pdefun(x,t,u,dudx,U)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;
% constant coefficient case
f1= @(x) 0;
%f2= @(x) 0;


c = hat_tau;
f = dudx;
s = [(1+f2(x))*U-u(1)];
end

function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = 0;
ql = 1;
pr = 0;
qr = 1;
end


function x = spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr)
xl2= center - r2;
xl3 =center - r3;
xr3= center + r3;
xr2= center + r2;
x_1= linspace(xl,xl2,Nx1);
x2= linspace(xl2,xl3,Nx2);
x3=linspace(xl3,xr3,Nx3);
x4= linspace(xr3,xr2,Nx2);
x5=linspace(xr2,xr,Nx1);
x=[x_1(1:end-1) x2(1:end-1) x3 x4(2:end) x5(2:end)];

end


% computes profile of V-vomponent of travelling front 
% for delta=0 and singular limit epsilon=0
function V0 = V0_init(xl,xr,center)
global ul;
global ur;
global c_limit;
global hat_tau;
ul=-1;
ur=1;
c0=c_limit;

lambda_plus= -c0*hat_tau/2+ sqrt(c0^2*hat_tau^2/4 +1);
lambda_min = -c0*hat_tau/2- sqrt(c0^2*hat_tau^2/4 +1);

B= lambda_plus/(lambda_plus-lambda_min)*(ul-ur);
A= lambda_min/lambda_plus*B;


x1=xl:0.01:center;
x2= (center+0.01):0.01:xr;

v1= ul + A*exp(lambda_plus*(x1-center));
v2 = ur + B*exp(lambda_min*(x2-center));

V0 = makima([x1 x2], [v1 v2]);

% v0= c0*hat_tau/sqrt(4+c0^2*hat_tau^2)
% values of q0 should be equal
%q0= (-c0*hat_tau/2+ sqrt(c0^2*hat_tau^2/4 +1))*(v0+1)
%q0= (-c0*hat_tau/2- sqrt(c0^2*hat_tau^2/4 +1))*(v0-1)


end