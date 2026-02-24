% simulation of PDE

% during the simulation the following methods can be used 
% for numerically computing partial derivatives along an array
% (i.e. spatial and temporal derivative of the PDE solution)

%method_derivatives1: (A(j+1)-A(j-1))/(2*h), not defined at enpoints of array A 
%method_derivatives2: extension of method_derivatives1 to also make sense at 
%end points of array
%method_derivatives3: the derivatives (of the PDE solution), are obtained
%directly by numerically solving the augmented PDE (U,V,U_s,V_s,U_x,V_x)

% in example 0, we will work with method_derivatives3. 
function simulate_pde_adaptivegrid_example0(eps,grid_interface)

global alpha;
global gamma;
global hat_tau;
global epsilon;
global f2;
global f2x
epsilon=eps;
alpha= 0.5 ;
gamma= 0.2;
hat_tau=1;

% method for computing numeric derivatives of pde solution
%method_derivatives1= true;
%method_derivatives2=true;
% method for computing numeric derivatives of pde solution
method_derivatives= 3;
method = "m"+ num2str(method_derivatives);


% generate initial condition at any location
z0=-2.5;


%example 0
[pf,pq,pv]= bounded_sol_ex0;
f2=@(x) ppval(pf,x);

x0=-15:0.05:22;

dfdx = numeric_derivative(x0,f2(x0));

pdfdx= makima(x0,dfdx);
f2x=@(x) ppval(pdfdx,x);

b= false;
if b
    figure()
    hold all
    plot(x0,f2(x0))
    plot(x0,f2x(x0))
    vbm= @(x) ppval(pv,x);
    qbm= @(x) ppval(pq,x);
    plot(x0,vbm(x0))
    plot(x0,qbm(x0))
    drawnow
end

xl= -10;
xr=22;

% upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling
cbar=1;

% grid parameters (near the interface the grid is finer)
r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front

T0= 1/2*r3/cbar;
T=24 ;
Tsteps= ceil(T/T0);
simulationtime= "simtime" +  num2str(T);

Nt=max(20,20*T0);

Nx1=50*r1;
Nx2=100*r2;
Nx3=max(30,ceil(grid_interface*2*r3));
grid= "adaptivegrid";

%load initial condition U_0 V_0
S=20;
x0= load( "x_initv2" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) +  "S"+ num2str(S)+ ".mat", "x0").x0;
u0 = load( "u_initv2" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + "S"+ num2str(S)+  ".mat","u0").u0;
v0 = load("v_initv2" + "z0" + num2str(z0)+   "eps" +  num2str(epsilon)+ "S"+ num2str(S)+   ".mat","v0").v0;


ppv= makima(x0,v0);
ppu= makima(x0,u0);
g = @(x) [ppval(ppu,x); ppval(ppv,x)];

u0=ppval(ppu,x0);
v0=ppval(ppv,x0);

f2=@(x) ppval(pf,x);
f2x=@(x) ppval(pdfdx,x);

% figure()
% hold all
% plot(x,f2(x))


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


%F0=figure();
%F1=figure();
%F2=figure();
%F3=figure();
%F4=figure();
%F5=figure();


currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid +method+ simulationtime);
mkdir(subFolder)

for t_counter=1:Tsteps
    step = "s"+ num2str(t_counter);
    disp(num2str(t_counter) + " : " + num2str(Tsteps))
    % center
    x= spatialgrid(center,r2,r3,Nx1,Nx2,Nx3,xl,xr);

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

        sol = pdepe(m,@pdefun,g,@bcfun,x,t);

        save(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti');

        u = sol(:,:,1);
        v = sol(:,:,2);


        ppv= makima(x,v(end,:));
        ppu= makima(x,u(end,:));
        g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    else

        sol = pdepe(m,@pdefun_derivatives,g,@bcfun_derivatives,x,t);


        save(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti');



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



    save(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ grid + simulationtime +method+  step +  ".mat"), 'z');

    % update center
    center = x(col(length(t)));

    % plot front profile
    %set(0,'CurrentFigure',F0)
    %hold all
    %A= g(x);
    % plot(x,A(1,:))
    % plot(x,A(2,:))
    % drawnow
    %  pause(0.01)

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


    end


    %      if method_derivatives == 2
    dudxb= zeros(size(u));
    dvdxb = zeros(size(v));

    for i=1:length(t)
        ui = u(i,:);
        vi = v(i,:);
        dudxb(i,:)= numeric_derivative(x,ui);
        dvdxb(i,:)= numeric_derivative(x,vi);
    end


    dudtb= zeros(size(u));
    dvdtb = zeros(size(v));

    for i=1:length(x)

        ui = u(:,i);
        vi = v(:,i);


        dudtb(:,i) = numeric_derivative(t,ui')';
        dvdtb(:,i) = numeric_derivative(t,vi')';

    end

    c3= ones(size(t));

    for i=1:length(t)
        c3(i)= -dudtb(i,col(i))/dudxb(i,col(i));

    end

    clearvars dudxb dvdxb dudtb dvdtb


    % front position with interpolation
    z2=zeros(size(t));
    c2=zeros(size(t));
    for i=1:length(t)
        % z(i)=x(col(i));

        x_a=x(col(i));
        u_a= u(i,col(i));

        if u_a<0
            x_b=x(col(i)+1);
            u_b = u(i,col(i)+1);
            % [u_a, u_b]
        else
            x_b=x(col(i)-1);
            u_b = u(i,col(i)-1);
            % [u_a, u_b]
        end

        D= (u_b-u_a)/(x_b-x_a);
        z2(i)= x_a-u_a/D;

        r=(x_b-z2(i))/(x_b-x_a);
        if u_a<0
            c2(i)= - (r*dudt(i,col(i))+(1-r)*dudt(i,col(i)+1))/(r*dudx(i,col(i))+ (1-r)*dudx(i,col(i)+1));
        else
            c2(i)= - (r*dudt(i,col(i)-1)+(1-r)*dudt(i,col(i)))/(r*dudx(i,col(i)-1)+ (1-r)*dudx(i,col(i)));
        end

    end


    % computes v*(s)=v(c(s),s) (value of v at jump)
    index=  size(u,1)*(col - 1) + row;
    vmin=v(index);


    % plot speed z'(s)
    c= ones(size(t));

    for i=1:length(t)
        c(i)= -dudt(i,col(i))/dudx(i,col(i));

    end

    save(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+ step +  ".mat"), 'c');

    % update plot front velocity computed using different mehods
    % set(0,'CurrentFigure',F1)
    % hold all
    % axis([0,T,0.7,1.05])
    % plot([0,T],[0.8,0.8],'k')
    % plot(ti(1+index1:end-index2),c(1+index1:end-index2))
    % plot(ti(1+index1:end-index2),c2(1+index1:end-index2),'r')
    % plot(ti(1+index1:end-index2),c3(1+index1:end-index2),'b')
    % drawnow

    %     cbound=cbar;
    %
    %     %max(abs(c));
    %     if cbound ~=0
    %         %axis([0,T,-2*cbound ,2*cbound])
    %         axis([0,T,-cbound ,cbound])
    %     end


    %plotting time s=t/epsilon^2 against position


    % update plot position against time
    % set(0,'CurrentFigure',F2)
    % hold all
    % plot(z,ti)
    % plot(z2,ti,'r')
    % axis([xl,xr,0,T])
    % drawnow

    % set(0,'CurrentFigure',F3)
    % hold all
    % plot(z(1+index1:end-index2),c(1+index1:end-index2));
    % axis([xl,xr,0.7, 1.05])
    % drawnow

    %set(0,'CurrentFigure',F4)
    %hold all
    %uvalue = ones(size(t));
    %for i=1:length(t)
    %   uvalue(i)= u(i,col(i));
    %end
    % plot value of u at interface, should be close to zero, grid should be
    % refined if too large
    %plot( ti, uvalue )
    %drawnow


end

%saveas(F1,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F1,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F2,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F2,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F3,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F3,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F4,[subFolder + '/uvalue.fig'    ],'fig')
%saveas(F4,[subFolder + '/uvalue.jpg' ],'jpg')

end


function [c,f,s] = pdefun(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;



c = [epsilon^2;hat_tau];
f = [epsilon^2;1].*dudx;
s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-u(2)];
end


% initial value to simulate background state u_b^-, v_b^-
function u0 = icfun2(x)
global epsilon;
global alpha;
global gamma;

% exact value background state for delta=0
% (background solutions stop to exist when imaginary parts of these roots
% (ul or ur) become nonzero
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
u0= [ul;ul];


end

% initial value to simulate background state u_b^+, v_b^+
function u0 = icfun3(x)
global epsilon;
global alpha;
global gamma;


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

y=  3*x2.^2-2*x2.^3;

end


function [c,f,s] = pdefun_derivatives(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;
global f2x;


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


% https://nl.mathworks.com/matlabcentral/answers/214743-taking-derivative-an-array-which-is-a-numerical-value-with-respect-to-another-array
function u0dx= numeric_derivative(x0,u0)

n=length(x0) ;
xd = diff([x0(3),x0,x0(n-2)]);  % <-- Corrected
ud = diff([u0(3),u0,u0(n-2)]);  % <-- Corrected
u0dx = (ud(1:end-1)./xd(1:end-1).*xd(2:end) ...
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