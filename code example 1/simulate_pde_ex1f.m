function simulate_pde_ex1f(u0,v0,x0,z0,T,eps)

global alpha;
global gamma;
global hat_tau;
global epsilon;
global f2;
global f2x
epsilon=eps;
alpha= -2 ;
gamma= -0.2;
hat_tau=1;


f2=@(x) 0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
    + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);

ppv= makima(x0,v0);
ppu= makima(x0,u0);

g = @(x) [ppval(ppu,x); ppval(ppv,x)];


Nt=30*T;
xl= -15;
xr=15;
Nx=400*ceil(xr-xl);
grid= "grid"+ num2str(400);
simulationtime= "simtime" +  num2str(T);
t= linspace(0,T,Nt);
x= linspace(xl,xr,Nx);

m=0;
sol = pdepe(m,@pdefun,g,@bcfun,x,t);

u = sol(:,:,1);
v = sol(:,:,2);

save( "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime +   ".mat", "sol");
save( "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "x");
save( "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "t");


% computes front position x=z(s), i.e. u(z(s),s)=0
% z(t(j))= x(col(t(j))
[m0,I]= min((u.^2)');
row = 1:size(u,1);
col = I;


% position of the front
z= ones(size(t));

for i=1:length(t)
    z(i)=x(col(i));
end


save( "frontposition" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime + ".mat", "z");

%index1=0;
%index2=0;
tmin=2;

% compute numerically partial derivatives of solution
z_primev1=zeros(size(t)); % front velocity
z_prime=zeros(size(t)); % front velocity


method_derivatives1=false;
if method_derivatives1
    %index1=1;
    %index2=1;
    %tmin=1+index1;
    % h= T/(Nt-1);
    dudtv1= zeros(size(u));
    dvdtv1 = zeros(size(v));
    h= t(2)-t(1);
    for i= tmin:(Nt-1)

        dvdtv1(i,:)= (v(i+1,:)-v(i-1,:))/(2*h);
        dudtv1(i,:)= (u(i+1,:)-u(i-1,:))/(2*h);

    end

    %hx=  (xr-xl)/(Nx-1);
    hx=x(2)-x(1);
    dudxv1= zeros(size(u));
    dvdxv1 = zeros(size(v));
    for i= 2:(Nx-1)
        dvdxv1(:,i)= (v(:,i+1)-v(:,i-1))/(2*hx);
        dudxv1(:,i)= (u(:,i+1)-u(:,i-1))/(2*hx);
    end
    for i=tmin:(Nt-1)

        z_primev1(i)= - dudtv1(i,col(i)) /dudxv1(i,col(i)) ;
    end
    save( "frontvelocity" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) +  grid + simulationtime + "v1"+  ".mat" , "z_primev1");

end

% clear variables to save memory
clearvars dudxv1 dudtv1 dvdxv1 dvdtv1

dudt= zeros(size(u));
dvdt = zeros(size(v));
dudx= zeros(size(u));
dvdx = zeros(size(v));
 method_derivatives2=true;
if method_derivatives2

    for i=1:length(t)

        ui = u(i,:);
        vi = v(i,:);


        dudx(i,:)= numeric_derivative(x,ui);
        dvdx(i,:)= numeric_derivative(x,vi);
    end
   
    for i=1:length(x)

        ui = u(:,i);
        vi = v(:,i);

        dudt(:,i) = numeric_derivative(t,ui')';
        dvdt(:,i) = numeric_derivative(t,vi')';

    end

    for i= 1: Nt

        z_prime(i)= - dudt(i,col(i)) /dudx(i,col(i)) ;
    end
    save( "frontvelocity" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime  + ".mat", "z_prime");
end


% computes v*(s)=v(c(s),s) (value of v at jump)
% index=  size(u,1)*(col - 1) + row;
% vmin=v(index);

%  figure()
%  hold all
% plot(z,z_prime);

end 

function [c,f,s] = pdefun(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;

f1= @(x) 0;

c = [epsilon^2;hat_tau];
f = [epsilon^2;1].*dudx;
s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-u(2)];
end


function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = [0;0];
ql = [1;1];
pr = [0;0];
qr = [1;1];
end


%https://nl.mathworks.com/matlabcentral/answers/214743-taking-derivative-an-array-which-is-a-numerical-value-with-respect-to-another-array
function u0dx= numeric_derivative(x0,u0)

n=length(x0) ;
xd = diff([x0(3),x0,x0(n-2)]);  % <-- Corrected
ud = diff([u0(3),u0,u0(n-2)]);  % <-- Corrected
u0dx = (ud(1:end-1)./xd(1:end-1).*xd(2:end) ...
    + ud(2:end)./xd(2:end).*xd(1:end-1)) ...
    ./ (xd(2:end)+xd(1:end-1));
end

