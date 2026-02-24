% simulation of PDE

% during the simulation the following methods can be used 
% for numerically computing partial derivatives along an array
% (i.e. spatial and temporal derivative of the PDE solution)

%method_derivatives1: (A(j+1)-A(j-1))/(2*h), not defined at enpoints of array A 
%method_derivatives2: extension of method_derivatives1 to also make sense at 
%end points of array
%method_derivatives3: the derivatives (of the PDE solution), are obtained
%directly by numerically solving the augmented PDE (U,V,U_s,V_s,U_x,V_x)

% we will work with method_derivatives3

function simulate_pde_adaptivegrid_ex3(epsilon)

global alpha;
global gamma;
global hat_tau;
global epsilon;
global ul;
global ur;

global xi0;
global x1;
global f2;
global f2x;

z0=0; % position of U_0

%epsilon=0.1;
hat_tau = 1;
gamma=0.2;
alpha=2.5;

delta =12;
delta_str="delta"+ num2str(delta);
f2=@(x)  - delta*exp(-40*(x+11).^2)   - delta*exp(-40*(x-11).^2);
f2x= @(x)   delta*80*(x+11).*exp(-40*(x+11).^2)+ delta*80*(x-11).*exp(-40*(x-11).^2);


%x=-4:0.01:3;
%y= f2(x);
%[v,q]= compute_bounded_sol(x,@(x) f2(x))
%figure()
%hold all
%plot(x,y)
%plot(x,v)
%plot(x,q)
%plot([-5,5],[0,0],'k')
%axis([-4,3,-1,1])


% method for computing numeric derivatives of pde solution
method_derivatives= 3;
method = "m"+ num2str(method_derivatives);

% compute background states (when f2=0)
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);





% 
%  x=0.005:0.005:15;
%  [v,q]= compute_bounded_solv2f(x,@(x) f2(x));
%  
%  x=[-flip(x),x];
%  figure()
%  hold all
%  plot(x,q)


%gamma/alpha


xl= -15;
xr=15;



cbar=5; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

r2= 3;
r1= (xr-xl)-2*r2;  % tails

r3=2*sqrt(epsilon);  % interface of front

T0= 1/2*r3/cbar;
T=41 ;
Tsteps= ceil(T/T0);
simulationtime= "simtime" +  num2str(T);

%t_counter=1;

Nt=10;
%10*T0;
t= linspace(0,T0,Nt);

Nx1=50*r1;
Nx2=100*r2;
Nx3=max(30,ceil(600*2*r3));
grid= "adaptivegrid";


% generate or load initial condition U_0 V_0
% to generate a 'good' initial condition we use the front profile for the
% constant coefficient PDE
generate = false;
% generate =true: generate initial condition from scratch
% generate=false: load initial condition from previous computation

if generate

    x0 = linspace(xl,xr,200*(xr-xl));
    % generates  front for delta2=0 with stable negative speed
    g=const_coeff_front(alpha,gamma,hat_tau,epsilon,z0,x0);

    IC= g(x0);
    u0 = IC(1,:);
    v0 = IC(2,:);
    save( "ICfun" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + ".mat", "g");
    save( "xinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat", "x0");
    save( "uinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat", "u0");
    save( "vinit" + "z0" + num2str(z0)+   "eps" +  num2str(epsilon) +  ".mat", "v0");

else
    x0= load( "xinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat", "x0").x0;
    u0 = load( "uinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat","u0").u0;
    v0 = load("vinit" + "z0" + num2str(z0)+   "eps" +  num2str(epsilon) +  ".mat","v0").v0;


end


ppv= makima(x0,v0);
ppu= makima(x0,u0);
g = @(x) [ppval(ppu,x); ppval(ppv,x)];


%figure()
%hold all
%plot(x,g(x))



B= false;
if method_derivatives ==3
    B=true;
end

if B
    
    dudx0= numeric_derivative(x0,u0);
    dvdx0= numeric_derivative(x0,v0);
    dudx20= numeric_derivative(x0,dudx0);
    dvdx20=numeric_derivative(x0,dvdx0);

    dudt0= dudx20 +1/epsilon^2*(u0-u0.^3)- 1/epsilon*(alpha*v0 + gamma);
    dvdt0= 1/hat_tau*(dvdx20 +(1-f2(x0)).*u0 - v0  );


    ppv= makima(x0,v0);
    ppu= makima(x0,u0);
    ppdudt= makima(x0,dudt0);
    ppdvdt= makima(x0,dvdt0);
    ppdudx= makima(x0,dudx0);
    ppdvdx= makima(x0,dvdx0);


    g = @(x) [ppval(ppu,x); ppval(ppv,x); ppval(ppdudt,x); ppval(ppdvdt,x); ppval(ppdudx,x);ppval(ppdvdx,x)];



end

center=z0;

F1=figure();
F2=figure();
F3=figure();
F4=figure();
%F5=figure();


currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid +method+ simulationtime');
mkdir(subFolder)


for t_counter=1:Tsteps
     step = "s"+ num2str(t_counter);
    disp("progress simulation: ")
     disp([t_counter,Tsteps])
     disp("current front position: " + num2str(center))
     

    x = spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr);

    if ~B
        IC= g(x);
        u0 = IC(1,:);
        v0 = IC(2,:);

        ppv= makima(x,v0);
        ppu= makima(x,u0);
        g = @(x) [ppval(ppu,x); ppval(ppv,x)];

    else
        IC= g(x);
        u0 = IC(1,:);
        v0 = IC(2,:);
        dudt0= IC(3,:);
        dvdt0= IC(4,:);
        dudx0= IC(5,:);
        dvdx0= IC(6,:);

        ppv= makima(x,v0);
        ppu= makima(x,u0);
        ppdudt= makima(x,dudt0);
        ppdvdt= makima(x,dvdt0);
        ppdudx= makima(x,dudx0);
        ppdvdx= makima(x,dvdx0);


        g = @(x) [ppval(ppu,x); ppval(ppv,x); ppval(ppdudt,x); ppval(ppdvdt,x); ppval(ppdudx,x);ppval(ppdvdx,x)];

    end


    t= linspace(0,T0,Nt);
    ti= linspace((t_counter-1)*T0, t_counter*T0,Nt);
    % make t slightly larger to anticipate computation of numeric
    % derivative pde solution in first index of next interation.
   
    
    m=0;
    %Nt

    if ~B
         %h= t(2)-t(1)
         %t= [t,t(end)+h, t(end)+ 2*h, t(end)+3*h ];
         %ti=[ti, ti(end)+ h, ti(end)+2*h, ti(end)+3*h] ;
        sol = pdepe(m,@pdefun,g,@bcfun,x,t);

        save(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti');

        u = sol(:,:,1);
        v = sol(:,:,2);


        ppv= makima(x,v(end,:));
        ppu= makima(x,u(end,:));
        g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    else

        sol = pdepe(m,@pdefun_derivatives,g,@bcfun_derivatives,x,t);
     
        
        save(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti');



        u = sol(:,:,1);
        v = sol(:,:,2);
        dudt=sol(:,:,3);
        dvdt=sol(:,:,4);
        dudx=sol(:,:,5);
        dvdx=sol(:,:,6);

        ppv= makima(x,v(end,:));
        ppu= makima(x,u(end,:));
        ppdudt= makima(x,dudt(end,:));
        ppdvdt= makima(x,dvdt(end,:));
        ppdudx= makima(x,dudx(end,:));
        ppdvdx= makima(x,dvdx(end,:));


        g = @(x) [ppval(ppu,x); ppval(ppv,x); ppval(ppdudt,x); ppval(ppdvdt,x);ppval(ppdudx,x);ppval(ppdvdx,x)];
    end


    %  set(0,'CurrentFigure',F6)
    %   hold all
    %  plot(x,g(x))

    % computes position x=z(s), i.e. u(z(s),s)=0
    % z(t(j))= x(col(t(j))
    [m0,I]= min((u.^2)');
    row = 1:size(u,1);
    col = I;


    % position of the front
    z= ones(size(t));
  
    for i=1:length(t)
        z(i)=x(col(i));
    end
 

    
save(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime +method+  step +  ".mat"), 'z');

    % update center
    center = x(col(length(t)));


    % save( "frontposition" + inhom+ "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + "delta"+ num2str(delta)+ num2str(delta)+ grid + simulationtime + ".mat", "z");


    % compute numerically partial derivatives of solution
    z_prime=zeros(size(t)); % front velocity


    index1=0;
    index2=0;

    if~B
        if method_derivatives == 1
            index1=1;
            index2=1;
            tmin=2;
            %h= T0/(Nt-1);
            h= t(2)-t(1);
            dudt= zeros(size(u));
            dvdt = zeros(size(v));
            for i= tmin:(Nt-1)

                dvdt(i,:)= (v(i+1,:)-v(i-1,:))/(2*h);
                dudt(i,:)= (u(i+1,:)-u(i-1,:))/(2*h);

            end

            %hx=  (xr-xl)/(Nx-1);
            dudx= zeros(size(u));
            dvdx = zeros(size(v));
            for i= 2:length(x)-1
                %(Nx-1)
                hx= x(i+1)-x(i-1);
                dvdx(:,i)= (v(:,i+1)-v(:,i-1))/hx;
                dudx(:,i)= (u(:,i+1)-u(:,i-1))/hx;
            end

        end

        if method_derivatives == 2
            n=length(x) ;
            xd = diff([x(3),x,x(n-2)]);  % <-- Corrected
            for i=1:length(t)

                ui = u(i,:);
                vi = v(i,:);

                ud = diff([ui(3),ui,ui(n-2)]);  % <-- Corrected
                vd = diff([vi(3),vi,vi(n-2)]);  % <-- Corrected
                dudx(i,:) = (ud(1:end-1)./xd(1:end-1).*xd(2:end) ...
                    + ud(2:end)./xd(2:end).*xd(1:end-1)) ...
                    ./ (xd(2:end)+xd(1:end-1));
                dvdx(i,:) = (vd(1:end-1)./xd(1:end-1).*xd(2:end) ...
                    + vd(2:end)./xd(2:end).*xd(1:end-1)) ...
                    ./ (xd(2:end)+xd(1:end-1));
            end

            n=length(t);
            td = diff([t(3),t,t(n-2)]);  % <-- Corrected
            td = td';
            for i=1:length(x)

                ui = u(:,i);
                vi = v(:,i);


                ud = diff([ui(3);ui;ui(n-2)]);  % <-- Corrected
                vd = diff([vi(3);vi;vi(n-2)]);  % <-- Corrected
                dudt(:,i) = (ud(1:end-1)./td(1:end-1).*td(2:end) ...
                    + ud(2:end)./td(2:end).*td(1:end-1)) ...
                    ./ (td(2:end)+td(1:end-1));
                dvdt(:,i) = (vd(1:end-1)./td(1:end-1).*td(2:end) ...
                    + vd(2:end)./td(2:end).*td(1:end-1)) ...
                    ./ (td(2:end)+td(1:end-1));
            end

        end
    end





    %    for i=tmin:(Nt-1)

    %      z_prime(i)= - dudt(i,col(i)) /dudx(i,col(i)) ;
    %  end
    % save( "frontvelocity" + inhom + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + "delta"+ num2str(delta)+ + num2str(delta)+ grid + simulationtime+ ".mat", "z_prime");





    % computes v*(s)=v(c(s),s) (value of v at jump)
    index=  size(u,1)*(col - 1) + row;
    vmin=v(index);



    % plot speed z'(s)
    c= ones(size(t));
   
    for i=1:length(t)
        c(i)= -dudt(i,col(i))/dudx(i,col(i));
       
    end

    save(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+ step +  ".mat"), 'c');

    %c= (1/epsilon^2)*c;
    set(0,'CurrentFigure',F1)
    hold all


  
   % if method_derivatives==2
    %plot(ti(2:end-1),c(2:end-1))
   
    plot(ti(1+index1:end-index2),c(1+index1:end-index2))

    
    cbound=cbar;
  
    %max(abs(c));
    if cbound ~=0
        %axis([0,T,-2*cbound ,2*cbound])
        axis([0,T,-cbound ,cbound])
    end


    %plotting time s=t/epsilon^2 against position


    set(0,'CurrentFigure',F2)
    hold all
    plot(z,ti)
    %axis([-1,1,0, T])
    axis([-10,10,0,T])
    drawnow

    set(0,'CurrentFigure',F3)
    hold all
   % if method_derivatives==2
   % plot(z(2:end-1),c(2:end-1));
    
    plot(z(1+index1:end-index2),c(1+index1:end-index2));

    
    drawnow
    axis([-10,10,-5 7])

    set(0,'CurrentFigure',F4)
    hold all

    uvalue = ones(size(t));
    for i=1:length(t)
        uvalue(i)= u(i,col(i));
    end
    plot( ti, uvalue )
    drawnow


end

saveas(F1,[subFolder + '/timevelocity.fig' ],'fig')
saveas(F1,[subFolder + '/timevelocity.jpg' ],'jpg')
saveas(F2,[subFolder + '/timevelocity.fig' ],'fig')
saveas(F2,[subFolder + '/timevelocity.jpg' ],'jpg')
saveas(F3,[subFolder + '/timevelocity.fig' ],'fig')
saveas(F3,[subFolder + '/timevelocity.jpg' ],'jpg')
saveas(F4,[subFolder + '/uvalue.fig'    ],'fig')
saveas(F4,[subFolder + '/uvalue.jpg' ],'jpg')


%saveas(F1,[pwd '/subFolderName/myFig.fig']);
%saveas(figure(1),[pwd '/subFolderName/myFig.fig']);
%saveas(figure(1),[pwd '/subFolderName/myFig.fig']);




end


function [c,f,s] = pdefun(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;
% constant coefficient case
f1= @(x) 0;
%f2= @(x) 0;


c = [epsilon^2;hat_tau];
f = [epsilon^2;1].*dudx;
s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-u(2)];
end

function u0 = icfun(x)
global epsilon;
global alpha;
global gamma;

% compute equilibria u_b^\pm(epsilon), for constant coefficient case

% zeroth order approximation
% ul=-1;
% ur=1;

% first order approximation
%ul= -1 + 0.5*(alpha-gamma)*epsilon
%ur= 1 + 0.5*(-alpha- gamma)*epsilon

% exact values
% (background solutions stop to exist when imaginary parts of these roots
% (ul or ur) become nonzero
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);


% u0 in a previous implementation
%u0 = [-1+2*smoothstep(-10-epsilon,-10+epsilon,x) ; -1+ 2*smoothstep(-10-1,-10+1,x) ];


% parameters controling center and steepness of u,v components of initial
% condition (front)
center=-1;
p = sort(roots([-2, 3, 0,  ul/(ur-ul)]));
shift = p(2);
b1=10;
b2=1;
a= 2*b1*epsilon*(1/2-shift);

%A1=ul+(ur-ul)*smoothstep(0,1,shift)
%A2=ul+(ur-ul)*smoothstep(center+a-b1*epsilon,center+a+b1*epsilon,center)
%A3= smoothstep(center+a-b1*epsilon,center+a+b1*epsilon,center)
%A4 = -2*shift^3+ 3*shift^2
%A5=  -(a-b1*epsilon)/(2*b1*epsilon)

u0=[ul+(ur-ul)*smoothstep(center+a-b1*epsilon,center+a+b1*epsilon,x) ; ul+ (ur-ul)*smoothstep(center-b2,center+b2,x) ];

end

% initial value to simulate background state u_b^-, v_b^-
function u0 = icfun2(x)
global epsilon;
global alpha;
global gamma;

%  leading term approximation of u_b^-
%u0 = [-1 ; -1];

% approximation based on delta=0
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
u0= [ul;ul];


end

function u0 = icfun3(x)
global epsilon;
global alpha;
global gamma;

%  leading term approximation of u_b^+
%u0 = [1 ; 1];

% approximation based on delta=0
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ur= max(r);
u0= [ur;ur];

end

function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = [0;0];
ql = [1;1];
pr = [0;0];
qr = [1;1];
end

% generates a front like initial condition
function y= smoothstep(a,b,x)
x2=  (x-a)./(b-a) ;

x2= min(max(x2,0),1);

%   if x> b
%   y=1;
%   elseif x<a
%       y=0;
%  else

y=  3*x2.^2-2*x2.^3;



%  end
end




function [c,f,s] = pdefun_derivatives(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;
global f2x;
% constant coefficient case
f1= @(x) 0;
%f2= @(x) 0;



c = [epsilon^2;hat_tau; epsilon^2; hat_tau; epsilon^2; hat_tau ];

f = [epsilon^2;1;epsilon^2;1;epsilon^2;1].*dudx;

s = [u(1)-u(1)^3-epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-u(2);...
    ((1 -3*u(1)^2)*u(3) - epsilon*alpha*u(4));  (1+f2(x))*u(3)-u(4);...
    ((1 -3*u(1)^2)*u(5) - epsilon*alpha*u(6));  (1+f2(x))*u(5)+f2x(x)*u(1)-u(6)];
end

function [pl,ql,pr,qr] = bcfun_derivatives(xl,ul,xr,ur,t)
pl = [0;0;0;0;0;0];
ql = [1;1;1;1;1;1];
pr = [0;0;0;0;0;0];
qr = [1;1;1;1;1;1];
end

function u0= numeric_derivative(x0,u0)

    n=length(x0) ;
    xd = diff([x0(3),x0,x0(n-2)]);  % <-- Corrected
    ud = diff([u0(3),u0,u0(n-2)]);  % <-- Corrected
    u0 = (ud(1:end-1)./xd(1:end-1).*xd(2:end) ...
        + ud(2:end)./xd(2:end).*xd(1:end-1)) ...
        ./ (xd(2:end)+xd(1:end-1));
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