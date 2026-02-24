% computes an interval [a,b] estimating the position z\in [a,b] of the stationary
% front for given epsilon>0.
% b-a \le tolerance = 0.0005.

% the algorithm is motivated by the theory that (for the setup/parameters of example 1)
%  there exist entire travelling fronts travelling away from the stationary front in both direction.
% the idea of the algorithm is to find pairs of intitial conditions at
% positions a, b which approximate the entire travelling front (profiles)
% and travel in opposite direction.

function [a,b]=find_stationary_frontf(z0_singular,eps)

global alpha;
global gamma;
global hat_tau;
global epsilon;

epsilon=eps;
alpha= -2 ;
gamma= -0.2;
hat_tau=1;


f2=@(x)  0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
    + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);


% the interval [a-r,a+r] should be large enough to contain the position of
% the stationary front.
center= z0_singular;
r=0.02;
a = center-r;
b=  center+r;

tolerance = 0.0005;
stable = false;

stable_str= 'unstable';
if stable
    stable_str= 'stable'
end


% specify spatial grid for numeric simulation of front
xl=-15;
xr=15;

r2= 3;
r1= (xr-xl)-2*r2;
r3=10*epsilon;
Nx1=50*r1;
Nx2=100*r2;
Nx3=300;

x = spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr);

x0 = linspace(xl,xr,40*(xr-xl));
g=const_coeff_front(alpha,gamma,hat_tau,epsilon,center,x0);

sol= g(x);
u_init=sol(1,:);
v_init =sol(2,:);

ppu=makima( x, u_init);
ppv=makima(x,v_init);

z0a=center;
xa=x;
ua =ppu;
va=ppv;
z0b=center;
xb=x;
ub =ppu;
vb=ppv;

% compute background states
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);


% find position of unstable stationary front for positive epsilon
% use bisection method on the interval [a,b] centered at the singular limit
% position of the stationary front

sequence  = [1 1 1 1/2 1/2 0.3 0.2];
Lsequence = length(sequence);

%F1=  figure();
%F2= figure();

while true
    for counter = 1:Lsequence

        T= sequence(counter);
        t= linspace(0,T,max(10,30*T));

        IC = @(x) [ppval(ppu,x); ppval(ppv,x)];
        m=0;
        sol = pdepe(m,@pdefun,IC,@bcfun,x,t);
        u = sol(:,:,1);
        v = sol(:,:,2);

        [m0,I]= min((u.^2)');
        row = 1:size(u,1);
        col = I;
        new_center=x(col(end));

        % new_center-center: distance travelled during simulation

        if new_center  == center
            ppu=makima(x+center-new_center, u(end,:));
            ppv=makima(x+center-new_center, v(end,:));
        else
            ppu=makima([x+center-new_center,xl,xr ] , [u(end,:),ul,ur ]);
            ppv=makima([x+center-new_center,xl,xr], [v(end,:),ul,ur]  );
        end

        g = @(x) [ppval(ppu,x); ppval(ppv,x)];

    end


    % solve PDE numerically

    T=12;
    t= linspace(0,T,max(10,30*T));

    IC = @(x) [ppval(ppu,x); ppval(ppv,x)];
    m=0;
    sol = pdepe(m,@pdefun,IC,@bcfun,x,t);

    u = sol(:,:,1);
    v = sol(:,:,2);

    u_init=u(end,:);
    v_init=v(end,:);


    % computes jump point x=z(s), i.e. u(z(s),s)=0
    % z(t(j))= x(col(t(j))
    [m0,col]= min((u_init.^2)');
    %col = I;
    new_center=x(col);
    disp("values of [a center  b] at beginning of loop")
    disp([a center b])

    if ~stable % finding unstable stationary front
        if(new_center-center<=0) % simulated front travelled to the left
            disp("update a")
            a=center;
            disp("a="+ a)

            z0a=a;
            z0b=b;
            xa=x;
            ua =ppu;
            va=ppv;
                        
        else  % simulated front travelled to the right
            disp("update b")
            b=center;
            disp("b="+ b)

            z0a=a;
            z0b=b;  
            xb=x;
            ub =ppu;
            vb=ppv;

        end
    else % finding stable stationary front
        if(new_center-center<=0) % simulated front travelled to the left
            disp("update b")
            b=center;
            disp("b=" + b)

        else  % simulated front travelled to the right
            disp("update a")
            a=center;
            disp("a="+ a)
        end
    end

    disp("value of center at end of loop")
    center=  (a+b)/2;
    disp("center="+ center)

    x = spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr);

    if (b-a<tolerance)
        break
    end
end

a=z0a;
b=z0b;

x= xa;
ppu=ua;
ppv=va;
save( stable_str+ "SFz0" + "a" +  "eps" +  num2str(epsilon) + ".mat", "z0a");
save( stable_str+ "SFx" + "a"+ "z0" + num2str(z0a)+  "eps" +  num2str(epsilon) + ".mat", "x");
save( stable_str + "SFu" + "a" + "z0" + num2str(z0a)+  "eps" +  num2str(epsilon) + ".mat", "ppu");
save( stable_str+ "SFv" + "a"+  "z0" + num2str(z0a)+  "eps" +  num2str(epsilon) + ".mat", "ppv");

x= xb;
ppu=ub;
ppv=vb;
save( stable_str+ "SFz0" + "b" +  "eps" +  num2str(epsilon) + ".mat", "z0b");
save( stable_str+ "SFx" + "b"+ "z0" + num2str(z0b)+  "eps" +  num2str(epsilon) + ".mat", "x");
save( stable_str + "SFu" + "b" + "z0" + num2str(z0b)+  "eps" +  num2str(epsilon) + ".mat", "ppu");
save( stable_str+ "SFv" + "b"+  "z0" + num2str(z0b)+  "eps" +  num2str(epsilon) + ".mat", "ppv");

end

function [c,f,s] = pdefun(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
% constant coefficient case
f1= @(x) 0;
f2=@(x) 0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
    + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);

c = [epsilon^2;hat_tau];
f = [epsilon^2;1].*dudx;
s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-(1+f1(x))*u(2)];
end

function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = [0;0];
ql = [1;1];
pr = [0;0];
qr = [1;1];
end

function x = spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr)
xl2= center - r2;
xl3 =center - r3;
xr3= center + r3;
xr2= center + r2;
x1= linspace(xl,xl2,Nx1);
x2= linspace(xl2,xl3,Nx2);
x3=linspace(xl3,xr3,Nx3);
x4= linspace(xr3,xr2,Nx2);
x5=linspace(xr2,xr,Nx1);
x=[x1(1:end-1) x2(1:end-1) x3 x4(2:end) x5(2:end)];

end