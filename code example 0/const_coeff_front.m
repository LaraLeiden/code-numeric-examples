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
xl=min(x0);
xr=max(x0);

S=1;
Nt=20*S;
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

IC= F(x0);
u0 = IC(1,:);
v0 = IC(2,:);

sol=pdepe(m,@pdefun0, F, @bcfun,x0,t);
u_1= sol(:,:,1);
v_1= sol(:,:,2);


[m0,I]= min((u_1.^2)');
row = 1:size(u_1,1);
col = I;
new_center=x0(col(end));



 dudx= zeros(size(u_1));
 dvdx = zeros(size(v_1));
  
 for i=1:length(t)
     ui = u_1(i,:);
     vi = v_1(i,:);
     dudx(i,:)= numeric_derivative(x0,ui);
     dvdx(i,:)= numeric_derivative(x0,vi);
 end
 
 
 dudt= zeros(size(u_1));
 dvdt = zeros(size(v_1));
  
 for i=1:length(x)

     ui = u_1(:,i);
     vi = v_1(:,i);


     dudt(:,i) = numeric_derivative(t,ui')';
     dvdt(:,i) = numeric_derivative(t,vi')';

 end

  c= ones(size(t));
    for i=1:length(t)
        c(i)= -dudt(i,col(i))/dudx(i,col(i));
       
    end      


 B=false;
 if B
 F1=figure();
 hold all
 T=t(end);
 plot(t,c)
 drawnow
 end


% new_center-center: distance travelled during simulation
ppu=makima(x0+center-new_center, u_1(end,:));
ppv=makima(x0+center-new_center, v_1(end,:));

g = @(x) [ppval(ppu,x); ppval(ppv,x)];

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

% https://nl.mathworks.com/matlabcentral/answers/214743-taking-derivative-an-array-which-is-a-numerical-value-with-respect-to-another-array
function u0dx= numeric_derivative(x0,u0)
  
    n=length(x0) ;

    xd = diff([x0(3),x0,x0(n-2)]);  % <-- Corrected
    ud = diff([u0(3),u0,u0(n-2)]);  % <-- Corrected
    u0dx = (ud(1:end-1)./xd(1:end-1).*xd(2:end) ...
        + ud(2:end)./xd(2:end).*xd(1:end-1)) ...
        ./ (xd(2:end)+xd(1:end-1));


end


