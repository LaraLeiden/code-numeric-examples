
% simulation of PDE

% during the simulation the following methods can be used 
% for numerically computing partial derivatives along an array
% (i.e. spatial and temporal derivative of the PDE solution)

%method_derivatives1: (A(j+1)-A(j-1))/(2*h), not defined at enpoints of array A 
%method_derivatives2: extension of method_derivatives1 to also make sense at 
%end points of array
%method_derivatives3: the derivatives (of the PDE solution), are obtained
%directly by numerically solving the augmented PDE (U,V,U_s,V_s,U_x,V_x)

% we will work with method_derivatives2
function simulate_pde_adaptivegrid_ex2v3(eps,c0,T)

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


f2= @(x) 0;
f2x = @(x) 0;

z0=0; % position of U_0

%epsilon=0.05;
epsilon=eps;
hat_tau = 1;
gamma=0.2;

grid = '';
%information on grid


% method for computing numeric derivatives of pde solution
method_derivatives= 2;
method="m2";

alpha=2.5;

% compute background states (when f2=0)
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
ur=max(r);


xl= -15;
xr=15;



cbar=5; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front


T0= 1/2*r3/cbar;
Tsteps= ceil(T/T0);
simulationtime= "simtime" +  num2str(T);

Nt=10;

Nx1=50*r1;
Nx2=100*r2;
Nx3=max(30,ceil(600*2*r3));
grid= "adaptivegrid";


% code for direction reversing front in absense of f2

%xi0=2/sqrt(epsilon);
x1=10;

myFolder=fullfile(pwd, "orbitsv3" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon));

str="Meps20";

tout2=load( fullfile(myFolder,"tfastm" + "c0" + num2str(c0)   + str+ ".mat"), "tout2" ).tout2;
stateout2=load(fullfile(myFolder, "upvqfastm" + "c0" + num2str(c0)  +str  + ".mat"), "stateout2" ).stateout2;
tout_slow_min=load( fullfile(myFolder,"tslowm" + "c0" + num2str(c0)     +str+ ".mat"), "tout_slow_min" ).tout_slow_min;
stateout_slow_min=load( fullfile(myFolder,"vqslowm" + "c0" + num2str(c0)    +str+ ".mat"), "stateout_slow_min").stateout_slow_min ;


tout=load( fullfile(myFolder, "tfastp" + "c0" + num2str(c0)   + str+".mat"), "tout" ).tout;
stateout=load( fullfile(myFolder, "upvqfastp" + "c0" + num2str(c0)   + str+ ".mat"), "stateout" ).stateout;
tout_slow_plus=load( fullfile(myFolder,"tslowp" + "c0" + num2str(c0)    +str+ ".mat"), "tout_slow_plus" ).tout_slow_plus;
stateout_slow_plus=load( fullfile(myFolder,"vqslowp" + "c0" + num2str(c0)   + str+ ".mat"), "stateout_slow_plus" ).stateout_slow_plus;


[b,I1]= min(abs(tout_slow_plus-6));
[b,I2]= min(abs(tout_slow_min-6));

M_eps_secondorder=true;
b1=0;
if M_eps_secondorder
    b1=b1-3/2*(1/2*epsilon*(alpha*stateout_slow_plus(1:I1,1)+gamma)).^2;
end

b2=0;
if M_eps_secondorder
    b2=b2+3/2*(1/2*epsilon*(alpha*stateout_slow_min(1:I2,1)+gamma)).^2;
end

b=false;
if b
    figure()
    hold all
    plot(tout*epsilon, stateout(:,1))
    plot(tout*epsilon, stateout(:,3))
    plot(tout_slow_plus(1:I1,:), stateout_slow_plus(1:I1,1))
    plot(tout_slow_plus(1:I1,:), 1-epsilon/2*(alpha*stateout_slow_plus(1:I1,1)+gamma)+b1)


    plot(-tout2*epsilon, stateout2(:,1))
    plot(-tout2*epsilon, stateout2(:,3))
    plot(-tout_slow_min(1:I2,:), stateout_slow_min(1:I2,1))
    plot(-tout_slow_min(1:I2,:), -1-epsilon/2*(alpha*stateout_slow_min(1:I2,1)+gamma)+b2)

    a=[1,1];
    plot([-x1,x1],ul*a,'b')
    plot([-x1,x1],ur*a,'b')
    axis([-x1,x1,-1,1])


    a=[1,1];
    plot([-x1,x1],ul*a,'b')
    plot([-x1,x1],ur*a,'b')
    axis([-x1,x1,-1,1])


end


x0=[xl; -flip(tout_slow_min(1:I2));  -flip(tout2*epsilon);  tout(2:end)*epsilon; tout_slow_plus(1:I1);  xr];
pu= [ul; -1-epsilon/2*(alpha*flip(stateout_slow_min(1:I2,1))+gamma)+flip(b2); flip(stateout2(:,1)); stateout(2:end,1); 1-epsilon/2*(alpha*stateout_slow_plus(1:I1,1)+gamma)+b1 ; ur ];
pv= [ul;flip(stateout_slow_min(1:I2,1)); flip(stateout2(:,3)); stateout(2:end,3); stateout_slow_plus(1:I1,1) ;  ur ];

ppv= makima(x0,pv);
ppu= makima(x0,pu);
u0 =pu;
v0=pv;
g = @(x) [ppval(ppu,x); ppval(ppv,x)];


B=true;

if B
    figure()
    hold all
    plot(tout*epsilon, stateout(:,1))
    plot(tout*epsilon, stateout(:,3))
    plot(tout_slow_plus, stateout_slow_plus(:,1))
    plot(tout_slow_plus, 1-epsilon/2*(alpha*stateout_slow_plus(:,1)+gamma))

    plot(-tout2*epsilon, stateout2(:,1))
    plot(-tout2*epsilon, stateout2(:,3))
    plot(-tout_slow_min, stateout_slow_min(:,1))
    plot(-tout_slow_min, -1-epsilon/2*(alpha*stateout_slow_min(:,1)+gamma))

    a=[1,1];
    plot([-x1,x1],ul*a,'b')
    plot([-x1,x1],ur*a,'b')
    axis([-x1,x1,-1,1])

    a=[1,1];
    plot([-x1,x1],ul*a,'b')
    plot([-x1,x1],ur*a,'b')
    axis([-x1,x1,-1,1])
    drawnow

end


B= false;
if method_derivatives ==3
    B=true;
end

if B
    x0=x0';
    u0=u0';
    v0=v0';
    g=extendIC(x0,u0,v0);

end

center=z0;

% F0=figure();
%F1=figure();
F2=figure();
% F3=figure();
% F4=figure();
%F5=figure();


currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid +method+ simulationtime);
mkdir(subFolder)



for t_counter=1:Tsteps
    step = "s"+ num2str(t_counter);
    disp("progress simulation: ")
    disp(num2str(t_counter) + ":" + num2str(Tsteps))
    disp("current front position: " + num2str(center))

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


    m=0; % input pdepe


    if ~B
        sol = pdepe(m,@pdefun,g,@bcfun,x,t);

        save(fullfile(subFolder, "PDEsimulation" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)+ grid + simulationtime+ method +  step +  ".mat"), 'ti');

        u = sol(:,:,1);
        v = sol(:,:,2);


        ppv= makima(x,v(end,:));
        ppu= makima(x,u(end,:));
        g = @(x) [ppval(ppu,x); ppval(ppv,x)];
    else

        sol = pdepe(m,@pdefun_derivatives,g,@bcfun_derivatives,x,t);


        save(fullfile(subFolder, "PDEsimulation" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol');
        save(fullfile(subFolder, "PDEsimulation_x" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x');
        save(fullfile(subFolder, "PDEsimulation_t" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)+ grid + simulationtime+ method +  step +  ".mat"), 'ti');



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

        if (t_counter == 3) || (t_counter == 10) || (t_counter == 20)
            g=extendIC(x, u(end,:),v(end,:));
        end

    end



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



    save(fullfile(subFolder, "frontposition"  +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)  + grid + simulationtime +method+  step +  ".mat"), 'z');

    % update center
    center = x(col(length(t)));

    if B
        % save( "frontposition" + inhom+ "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + "delta"+ num2str(delta)+ num2str(delta)+ grid + simulationtime + ".mat", "z");
        if t_counter>=3
            set(0,'CurrentFigure',F0)
            hold all
            A= g(x);
            plot(x,A(3,:),'r')
            plot(x,A(5,:),'b')
            drawnow
        end
    end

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
    save(fullfile(subFolder, "frontvelocity" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + "m2"+ step +  ".mat"), 'c3');

    clearvars dudxb dvdxb dudtb dvdtb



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

    save(fullfile(subFolder, "frontvelocity" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+ step +  ".mat"), 'c');

    %  %c= (1/epsilon^2)*c;
    %  set(0,'CurrentFigure',F1)
    %  hold all
    %
    % % if method_derivatives==2
    %  %plot(ti(2:end-1),c(2:end-1))
    %
    %  plot(ti(1+index1:end-index2),c(1+index1:end-index2))
    %  plot(ti(2:end-1),c3(2:end-1),'b')
    %  axis([0,T, -5, 7] )


    %     cbound=cbar;
    %
    %     %max(abs(c));
    %     if cbound ~=0
    %         %axis([0,T,-2*cbound ,2*cbound])
    %         axis([0,T,-cbound ,cbound])
    %     end


    %plotting time s=t/epsilon^2 against position


    set(0,'CurrentFigure',F2)
    hold all
    plot(z,ti)
    %axis([-1,1,0, T])
    axis([-10,10,0,T])
    drawnow

    %  set(0,'CurrentFigure',F3)
    %  hold all
    % % if method_derivatives==2
    % % plot(z(2:end-1),c(2:end-1));
    %
    %  plot(z(1+index1:end-index2),c(1+index1:end-index2));
    %  plot(z(2:end-1),c3(2:end-1),'b');


    % drawnow
    % axis([-10,10,-5 7])
    %
    % set(0,'CurrentFigure',F4)
    % hold all
    %
    % uvalue = ones(size(t));
    % for i=1:length(t)
    %     uvalue(i)= u(i,col(i));
    % end
    % plot( ti, uvalue )
    % drawnow


end

% saveas(F1,[subFolder + '/timevelocity.fig' ],'fig')
% saveas(F1,[subFolder + '/timevelocity.jpg' ],'jpg')
saveas(F2,[subFolder + '/timepos.fig' ],'fig')
saveas(F2,[subFolder + '/timepos.jpg' ],'jpg')
% saveas(F3,[subFolder + '/posvelocity.fig' ],'fig')
% saveas(F3,[subFolder + '/posvelocity.jpg' ],'jpg')
% saveas(F4,[subFolder + '/uvalue.fig'    ],'fig')
% saveas(F4,[subFolder + '/uvalue.jpg' ],'jpg')


%saveas(F1,[pwd '/subFolderName/myFig.fig']);
%saveas(figure(1),[pwd '/subFolderName/myFig.fig']);
%saveas(figure(1),[pwd '/subFolderName/myFig.fig']);

%writeVideo(movieWriter,movie) ;
%close(movieWriter) ;

end

%end


function [c,f,s] = pdefun(x,t,u,dudx)
global epsilon;
global alpha;
global gamma;
global tau;
global hat_tau;
global f2;
% constant coefficient case



c = [epsilon^2;hat_tau];
f = [epsilon^2;1].*dudx;
s = [u(1)-u(1)^3 - epsilon*(alpha*u(2)+gamma); (1+f2(x))*u(1)-u(2)];
end


% initial value to simulate background state u_b^-, v_b^-
function u0 = icfun2(x)
global epsilon;
global alpha;
global gamma;

% approximation based on delta=0
r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
ul= min(r);
u0= [ul;ul];


end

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

function g= extendIC(x0,u0,v0)
global epsilon
global alpha
global gamma
global hat_tau
global f2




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


