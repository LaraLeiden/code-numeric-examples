function direction_reversing_front3(eps,c0)

global epsilon;
global hat_tau;
global gamma;
global alpha

global ul;
global ur;

global xi0;
global x1;
global tol1;
global tol2;

global v0eps0;


global M_eps_secondorder ;
global subFolder;

M_eps_secondorder=false;

epsilon=eps;
%epsilon=0.05;
hat_tau = 1;
gamma=0.2;

xi0=1/sqrt(epsilon);
x1=10;
tol1= 1e-8;
tol2= 1e-12;
hat_tau=1;
alpha = 2.5;


% compute background states
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);


%options = optimset('Display','iter','PlotFcns',@optimplotfval, 'TolFun', 1e-9, 'TolX', 1e-9,'MaxIter',2500,'MaxFunEvals',2500);


options = optimset('TolFun', 1e-6, 'TolX', 1e-6,'MaxIter',2500,'MaxFunEvals',2500);


currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "orbitsv3" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon));
mkdir(subFolder)

v0eps0=(sqrt(2)/3*c0-gamma)/alpha;

b1=true;  % construct forward and backward asymptotic orbits to background states using 'shooting' approach

if b1
  

    %options2 = optimset('PlotFcns',@optimplotfval, 'Display','iter','TolX', 1e-7);
    % g=@(q) objectivefcn4(q,c0);
    %[q1,e1]= fminbnd(g, 0.4,1.1,options2)

    r=0.2;
    threshold=0.0001;

    q1=0.7;
    qa=q1-r;
    qb=q1+r;


    F=figure();
    hold all
    while true
     
        [v0,p0]= orbit_in_intersection(q1,c0);
        opts = odeset('RelTol',tol1,'AbsTol',tol2);

        tspan=0:0.01:xi0;
        initial = [0,p0,v0,q1,c0 ];
        [tout,stateout]= ode45(@Derivatives,tspan,initial,opts);

        tspan=epsilon*xi0:0.2:x1;
        m=ceil(size(stateout,1));

        v0=stateout(m,3);
        q0=stateout(m,4);
        initial2= [v0,q0,c0];
        [tout_slow_plus,stateout_slow_plus]= ode45(@Derivatives_slow_plus,tspan,initial2,opts);

        v= stateout_slow_plus(:,1);

        vmax= max(v);
        if vmax> ur+0.1
            qb=q1;

        else
            qa=q1;
        end

        set(0,'CurrentFigure',F)
        hold all
        plot(stateout(:,3), stateout(:,4))
        plot(stateout_slow_plus(:,1), stateout_slow_plus(:,2))
        plot(ur,0,'bo')
        axis([-1,1,-1,1])

        q1=(qa+qb)/2;


        if qb-qa <threshold

            break

        end

    end

    [v0,p0]= orbit_in_intersection(q1,c0);
    opts = odeset('RelTol',tol1,'AbsTol',tol2);

    tspan=0:0.01:xi0;
    initial = [0,p0,v0,q1,c0 ];
    [tout,stateout]= ode45(@Derivatives,tspan,initial,opts);

    tspan=epsilon*xi0:0.2:x1;
    m=ceil(size(stateout,1));

    v0=stateout(m,3);
    q0=stateout(m,4);
    initial2= [v0,q0,c0];
    [tout_slow_plus,stateout_slow_plus]= ode45(@Derivatives_slow_plus,tspan,initial2,opts);


    save(fullfile(subFolder, "tfastp" + "c0" + num2str(c0)    + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "tout" );
    save(fullfile(subFolder, "upvqfastp" + "c0" + num2str(c0)  + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "stateout" );
    save(fullfile(subFolder, "tslowp" + "c0" + num2str(c0)  + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "tout_slow_plus" );
    save(fullfile(subFolder, "vqslowp" + "c0" + num2str(c0)    + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "stateout_slow_plus" );



    q2=0.7;
    qa=q1-r;
    qb=q1+r;

    while true
        [v0,p0]= orbit_in_intersection(q2,c0);
        opts = odeset('RelTol',tol1,'AbsTol',tol2);

        tspan=0:0.01:xi0;
        initial = [0,p0,v0,q2,c0 ];
        [tout2,stateout2]= ode45(@Derivatives2,tspan,initial,opts);

        tspan=epsilon*xi0:0.2:x1;
        m=ceil(size(stateout2,1));

        v0=stateout2(m,3);
        q0=stateout2(m,4);
        initial2= [v0,q0,c0];
        [tout_slow_min,stateout_slow_min]= ode45(@Derivatives_slow_min,tspan,initial2,opts);

        v= stateout_slow_min(:,1);

        vmin= min(v);
        if vmin< ul-0.1
            qb=q2;

        else
            qa=q2;
        end

        set(0,'CurrentFigure',F)
        hold all
        plot(stateout2(:,3), stateout2(:,4))
        plot(stateout_slow_min(:,1), stateout_slow_min(:,2))
        plot(ul,0,'bo')
        axis([-1,1,-1,1])

        q2=(qa+qb)/2;

        if qb-qa <threshold

            break

        end

    end

    [v0,p0]= orbit_in_intersection(q2,c0);
    opts = odeset('RelTol',tol1,'AbsTol',tol2);

    tspan=0:0.01:xi0;
    initial = [0,p0,v0,q2,c0 ];
    [tout2,stateout2]= ode45(@Derivatives2,tspan,initial,opts);

    tspan=epsilon*xi0:0.2:x1;
    m=ceil(size(stateout2,1));

    v0=stateout2(m,3);
    q0=stateout2(m,4);
    initial2= [v0,q0,c0];
    [tout_slow_min,stateout_slow_min]= ode45(@Derivatives_slow_min,tspan,initial2,opts);

    save(fullfile(subFolder, "tfastm" + "c0" + num2str(c0)    + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "tout2" );
    save(fullfile(subFolder, "upvqfastm" + "c0" + num2str(c0)  + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "stateout2" );
    save(fullfile(subFolder, "tslowm" + "c0" + num2str(c0)  + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "tout_slow_min" );
    save(fullfile(subFolder, "vqslowm" + "c0" + num2str(c0)    + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "stateout_slow_min" );


    d=q1-q2
    save(fullfile(subFolder, "d" + "c0" + num2str(c0)    + "Meps2" + num2str(M_eps_secondorder)+   ".mat"), "d" );



end
end


function dstatedt= Derivatives(t,state)
global epsilon;
global alpha;
global hat_tau;
global gamma;
c=state(5);

t=0;
if state(1)>1.5
    t= smoothstep(1.5,2,state(1));
end

if state(1)<-1.5
    t= 1-smoothstep(-2,-1.5,state(1));
end

s=0;
if state(2)>1.5
    s= smoothstep(1.5,2,state(2));
end

if state(2)<-1.5
    s= 1-smoothstep(-2,-1.5,state(2));
end


dstatedt=[ (1-t)*state(2)-t*state(1); (1-s)*(-state(1)+state(1)^3  + epsilon*(alpha*state(3)+gamma)-epsilon*c*state(2))-s*state(2); epsilon*state(4) ; epsilon*(state(3)-state(1)-hat_tau*c*state(4));0];
end


function dstatedt= Derivatives2(t,state)
global epsilon;
global alpha;
global hat_tau;
global gamma;
c=state(5);

t=0;
if state(1)>1.5
    t= smoothstep(1.5,2,state(1));
end

if state(1)<-1.5
    t= 1-smoothstep(-2,-1.5,state(1));
end


s=0;
if state(2)>1.5
    s= smoothstep(1.5,2,state(2));
end

if state(2)<-1.5
    s= 1-smoothstep(-2,-1.5,state(2));
end

dstatedt=-[ (1-t)*state(2)+t*state(1); (1-s)*(-state(1)+state(1)^3+epsilon*(alpha*state(3)+gamma)-epsilon*c*state(2))+s*state(2) ; epsilon*state(4) ; epsilon*(state(3)-state(1)-hat_tau*c*state(4));0 ];
end

function dstatedt= Derivatives_slow_plus(t,state)
global epsilon;
global alpha;
global hat_tau;
global gamma;
global ur;

global M_eps_secondorder
c=state(3);

t=0;
if state(1)>1.5
    t= smoothstep(1.5,2,state(1));
end

if state(1)<-1.5
    t= 1-smoothstep(-2,-1.5,state(1));
end


s=0;
if state(2)>1.5
    s= smoothstep(1.5,2,state(1));
end

if state(2)<-1.5
    s= 1-smoothstep(-2,-1.5,state(1));
end


%u=ur;
u = 1-epsilon*(alpha*state(1)+gamma)/2;

if M_eps_secondorder

    u= u-3/2*(1/2*epsilon*(alpha*state(1)+gamma))^2;
end


dstatedt=[(1-t)*state(2)-t*state(1) ; (1-s)*((state(1)-u -hat_tau*c*state(2)))-s*state(2);0];
end


function dstatedt= Derivatives_slow_min(t,state)
global epsilon;
global alpha;
global hat_tau;
global gamma;
global M_eps_secondorder;
c=state(3);



t=0;
if state(1)>1.5
    t= smoothstep(1.5,2,state(1));
end

if state(1)<-1.5
    t= 1-smoothstep(-2,-1.5,state(1));
end


s=0;
if state(2)>1.5
    s= smoothstep(1.5,2,state(2));
end

if state(2)<-1.5
    s= 1-smoothstep(-2,-1.5,state(2));
end

%u=ul;
u = -1-epsilon*(alpha*state(1)+gamma)/2;

if M_eps_secondorder
    u = u+ 3/2*(1/2*epsilon*(alpha*state(1)+gamma))^2;
end

dstatedt=-[(1-t)*state(2)+t*state(1) ; (1-s)*((state(1)-u -hat_tau*c*state(2)))+s*state(2);0];
end


% Given an initial condition  (u,p,v,q,c)=(0,p,v0,q0,c0) in the 
% slice {u=0}, the function measures (approximates) how far the orbit is from
% W^s(M_eps^-)\cap W^u(M_eps^+). Larger values of the output e correspond
% to larger distance

function e= objectivefcn3(p,v0,q0,c0)
global ul;
global ur;
global epsilon
global alpha
global gamma;
global xi0;
global x1;
global tol1;
global tol2;
global M_eps_secondorder
opts = odeset('RelTol',tol1,'AbsTol',tol2);

%fast flow
tspan=0:0.01:xi0;
initial = [0,p,v0,q0,c0 ];
[tout,stateout]= ode45(@Derivatives,tspan,initial,opts);
[tout2,stateout2]= ode45(@Derivatives2,tspan,initial,opts);



m=size(stateout,1);
m0= ceil(1/2* m);

% first order approximation for M_eps^\pm
u1 = 1-epsilon*(alpha*stateout(m0:m,3)+gamma)/2;
u2 = -1-epsilon*(alpha*stateout2(m0:m,3)+gamma)/2;

p1=0;
p2=0;

% second order approximation for M_eps^\pm
if M_eps_secondorder
    u1= u1-3/2*(1/2*epsilon*(alpha*stateout(m0:m,3)+gamma)).^2;
    u2 = u2+ 3/2*(1/2*epsilon*(alpha*stateout2(m0:m,3)+gamma)).^2;
    p1=-alpha/2*stateout(m0:m,4);
    p2=-alpha/2*stateout2(m0:m,4);
end



e=sum(abs(stateout(m0:m,1)-u1)) + sum(abs(stateout2(m0:m,1)-u2))+...
    sum(abs(stateout(m0:m,2)-p1)) + sum(abs(stateout2(m0:m,2)-p2));
%+ sum(abs(stateout_slow_plus(4:n_slow,2)))+  sum(abs(stateout_slow_min(4:n_slow,2)));


end


% determine v0 and p component of touchdown/takeoff curves as function of
% q and c0. Given fixed q and c0 there is a unique point (u,p,v,q,c)=(0,p,v0,q,c0) in 
% W^u(M_eps^-)\cap W^s(M_\eps^+) cap {u=0}.  

function [v0,p]= orbit_in_intersection(q,c0)

global v0eps0;

%opts = odeset('RelTol',tol1,'AbsTol',tol2);

p0= 1/2*sqrt(2);
options = optimset('TolFun', 1e-6, 'TolX', 1e-6,'MaxIter',2500,'MaxFunEvals',2500);
g1 = @(v) objectivefcn3(fminsearch( @(p) objectivefcn3(p,v,q,c0) ,p0,options),v,q,c0);

v0=v0eps0;
r=0.01;
vm = v0;

v0 = fminbnd(g1, vm-r,vm+r);
g= @(p) objectivefcn3(p,v0,q,c0);
[p,fval]  = fminsearch(g,p0,options);

end


function y= smoothstep(a,b,x)
x2=  (x-a)./(b-a) ;

x2= min(max(x2,0),1);

y=  3*x2.^2-2*x2.^3;



end
