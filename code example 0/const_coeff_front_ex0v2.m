% numerically computes the (stable) travelling front for the constant coefficient
% model (delta=0), using two stages.
% first the function const_coeff_front is called to generate a crude approximation
% the initial approximation is then refined by taking the output of the
% first step as an initial condition and simulating the PDE.

% during the simulation of the PDE the following methods can be used 
% for numerically computing partial derivatives along an array
% (i.e. spatial and temporal derivative of the PDE solution)

%method_derivatives1: (A(j+1)-A(j-1))/(2*h), not defined at enpoints of array A 
%method_derivatives2: extension of method_derivatives1 to also make sense at 
%end points of array
%method_derivatives3: the derivatives (of the PDE solution), are obtained
%directly by numerically solving the augmented PDE (U,V,U_s,V_s,U_x,V_x)

% in the current setting, method_derivatives2 is used 
function [g,x]=const_coeff_front_ex0v2(alpha0,gamma0,hat_tau0,epsilon0,z0,S,xl0,xr0)

global alpha;
global gamma;
global hat_tau;
global epsilon;
global f2;
global f2x
epsilon=epsilon0;
alpha= alpha0 ;
gamma= gamma0;
hat_tau=hat_tau0;
center = z0;

f2= @(x) 0;
f2x= @(x) 0;


% method for computing numeric derivatives of pde solution
%method_derivatives1= true;
%method_derivatives2=true;
% method for computing numeric derivatives of pde solution
method_derivatives= 2;
method = "m"+ num2str(method_derivatives);


% enlarge spatial grid at tails
buffer=5;
xl=xl0-buffer;
xr=xr0+buffer;

% upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling
cbar=1;

r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front

T0= 1/2*r3/cbar;
T=S ;
Tsteps= ceil(T/T0);
simulationtime= "simtime" +  num2str(T);


Nt=max(15,20*T0);

Nx1=50*r1;
Nx2=100*r2;
Nx3=max(30,ceil(600*2*r3));
grid= "adaptivegrid";

% generate or load  initial condition U_0 V_0
% crude approximation for final result
x0 = linspace(xl,xr,100*(xr-xl));
g=const_coeff_front(alpha,gamma,hat_tau,epsilon,z0,x0);

IC= g(x0);
u0 = IC(1,:);
v0 = IC(2,:);


ppv= makima(x0,v0);
ppu= makima(x0,u0);

g = @(x) [ppval(ppu,x); ppval(ppv,x)];

u0=ppval(ppu,x0);
v0=ppval(ppv,x0);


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

%F1=figure();
%F2=figure();
%F3=figure();
%F4=figure();
%F5=figure();
% currentdirectory = pwd;
% subFolder = fullfile(currentdirectory, "GenerateIC" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid +method+ simulationtime);
% mkdir(subFolder)


for t_counter=1:Tsteps
    step = "s"+ num2str(t_counter);
    disp(num2str(t_counter) + " : " + num2str(Tsteps))
    %[t_counter,Tsteps]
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


    if ~B
        sol = pdepe(m,@pdefun,g,@bcfun,x,t);

        %save(fullfile(subFolder, "ICPDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        %save(fullfile(subFolder, "ICPDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x');
        %save(fullfile(subFolder, "ICPDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti');

        u = sol(:,:,1);
        v = sol(:,:,2);


        ppv= makima(x,v(end,:));
        ppu= makima(x,u(end,:));
        g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    else

        sol = pdepe(m,@pdefun_derivatives,g,@bcfun_derivatives,x,t);


        %save(fullfile(subFolder, "ICPDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        %save(fullfile(subFolder, "ICPDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ grid + simulationtime + method+ step +  ".mat"), 'x');
        %save(fullfile(subFolder, "ICPDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti');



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



    % computes position x=z(s), i.e. u(z(s),s)=0
    % z(t(j))= x(col(t(j))
    [m0,I]= min((u.^2)');
    row = 1:size(u,1);
    col = I;
    new_center=x(col(end));

    % position of the front
    z= ones(size(t));

    for i=1:length(t)
        z(i)=x(col(i));
    end

    %save(fullfile(subFolder, "ICfrontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ grid + simulationtime +method+  step +  ".mat"), 'z');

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


            dudx= zeros(size(u));
            dvdx = zeros(size(v));

            for i=1:length(t)
                ui = u(i,:);
                vi = v(i,:);
                dudx(i,:)= numeric_derivative(x,ui);
                dvdx(i,:)= numeric_derivative(x,vi);
            end


            dudt= zeros(size(u));
            dvdt = zeros(size(v));

            for i=1:length(x)

                ui = u(:,i);
                vi = v(:,i);


                dudt(:,i) = numeric_derivative(t,ui')';
                dvdt(:,i) = numeric_derivative(t,vi')';

            end


        end
    end


    %    for i=tmin:(Nt-1)
    %      z_prime(i)= - dudt(i,col(i)) /dudx(i,col(i)) ;
    %  end
    % save( "frontvelocity" + inhom + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + "delta"+ num2str(delta)+ + num2str(delta)+ grid + simulationtime+ ".mat", "z_prime");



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

    %save(fullfile(subFolder, "ICfrontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+ step +  ".mat"), 'c');

 
    %set(0,'CurrentFigure',F1)
    %hold all
    %axis([0,T,0.7,1.05])
    %plot([0,T],[0.8,0.8],'k')
    %plot(ti(1+index1:end-index2),c(1+index1:end-index2))
    %plot(ti(1+index1:end-index2),c2(1+index1:end-index2),'r')
    %drawnow
    
    % if method_derivatives==2
    %plot(ti(2:end-1),c(2:end-1))

    cbound=cbar;

    %max(abs(c));
    if cbound ~=0
        %axis([0,T,-2*cbound ,2*cbound])
        axis([0,T,-cbound ,cbound])
    end


    %plotting time s=t/epsilon^2 against position

    %set(0,'CurrentFigure',F2)
    %hold all
    %plot(z,ti)
    %plot(z2,ti,'r')
    %axis([z0,3,0,T])
    %drawnow

    %set(0,'CurrentFigure',F3)
    %hold all
    %plot(z(1+index1:end-index2),c(1+index1:end-index2));
    %plot([z0,3],[0.8,0.8],'k')
    %axis([z0,3,0.7, 1.05])
    %drawnow
    % if method_derivatives==2
    % plot(z(2:end-1),c(2:end-1));

    %set(0,'CurrentFigure',F4)
    %hold all
    %uvalue = ones(size(t));
    %for i=1:length(t)
    %    uvalue(i)= u(i,col(i));
    %end
    %plot( ti, uvalue )
    %drawnow


    % new_center-center: distance travelled during simulation

    if abs(new_center-z0)> buffer/2
    ppu=makima(x+z0-new_center, u(end,:));
    ppv=makima(x+z0-new_center, v(end,:));
     
    g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    center=z0;
    end

    % return generated initial condition g
    if t_counter== Tsteps
 
    ppu=makima(x+z0-new_center, u(end,:));
    ppv=makima(x+z0-new_center, v(end,:));

    g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    %center=new_center;
    x=spatialgrid(z0,r2,r3,Nx1,Nx2,Nx3,xl,xr);
    end

end

%saveas(F1,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F1,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F2,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F2,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F3,[subFolder + '/timevelocity.fig' ],'fig')
%saveas(F3,[subFolder + '/timevelocity.jpg' ],'jpg')
%saveas(F4,[subFolder + '/uvalue.fig'    ],'fig')
%saveas(F4,[subFolder + '/uvalue.jpg' ],'jpg')

%average_speed=(center-z0)/T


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


function [pl,ql,pr,qr] = bcfun(xl,ul,xr,ur,t)
pl = [0;0];
ql = [1;1];
pr = [0;0];
qr = [1;1];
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