
clear
hat_tau = 1;
gamma=0.2;
z0=0; % position of U_0
delta =12;
delta_str="delta"+ num2str(delta);
Alpha=2.5;

line_width=1.4;

f2=@(x)  - delta*exp(-40*(x+11).^2)   - delta*exp(-40*(x-11).^2);
x= -20:0.005:20;
xr=25;
vb =load( "vb" + "xr" + num2str(xr) + delta_str + ".mat", "v").v;
qb=load( "qb" + "xr" + num2str(xr) + delta_str + ".mat", "q").q;

 F=figure();
 hold all
 plot(x,qb(x),'LineWidth', line_width)
   xlabel('$x$', 'Interpreter','latex')

saveas(F,[pwd + "/qbminex3.fig" ],'fig')
saveas(F,[pwd + "/qbminex3.jpg" ],'jpg')
saveas(F,[pwd + "/qbminex3.pdf" ],'pdf')


    r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-Alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);


B= true;

if B
F1= figure(); % time versus front velocity
F2= figure(); % position verus time
F3= figure(); % position versus velocity   

c_limit=r(2);
M1=150000;
Rt=40;
tmax=41;
%delta=12;
%delta_str="delta"+ num2str(delta);
seed = 54044;
%delayeq_data=load('delaysol_linf2z00dc0-4.3851M100000R100tmax40delta12.mat','grid').grid;
 % delaysol_linc0-4.405M150000R40seed54044tmax41delta12
  
delayeq_data=load( "delaysol_lin"  + "c0"+ num2str(c_limit,4) +  "M" + num2str(M1)+ "R" + num2str(Rt) + "seed" + num2str(seed) + "tmax" + num2str(tmax)  + delta_str + ".mat", "grid" ).grid;


%color=[0.635 0.078 0.184];
color=[0.929 0.694 0.125];

set(0,'CurrentFigure',F1)
hold all
    xlabel('time $s$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')


plot(delayeq_data(1,:), delayeq_data(3,:),'Color',color,'LineWidth', line_width)


set(0,'CurrentFigure',F2)
hold all

plot(delayeq_data(2,:), delayeq_data(1,:),'Color',color,'LineWidth', line_width)
    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('time $s$','Interpreter','latex')


set(0,'CurrentFigure',F3)
hold all

plot(delayeq_data(2,:), delayeq_data(3,:),"Color",color,'LineWidth', line_width)
    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')
axis([-11, 11, -7,7])


xl=-15;
xr=15;

cbar=5; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

color_array= [1 0 1;  0.635 0.078 0.184];
epsilon_values=[0.05,0.1]; 



for j=1:length(epsilon_values)

epsilon=epsilon_values(j);
color= color_array(j,:); 

grid= "adaptivegrid";
T=41;
simulationtime= "simtime" +  num2str(T);
r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front
T0= 1/2*r3/cbar;
Tsteps= ceil(T/T0);
Nt=10;
t= linspace(0,Tsteps*T0 ,Tsteps*Nt);
t=zeros(Tsteps*Nt,1);
z= zeros(Tsteps*Nt,1);


z2=z;

method_derivatives=3;
method="m3";
currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);


    c= 0*z;

    for t_counter=1:Tsteps
    [t_counter, Tsteps]
        step = "s"+ num2str(t_counter);

%       sol= load(fullfile(subFolder, "PDEsimulaton" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
%       x=   load(fullfile(subFolder, "PDEsimulaton_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;

%        u = sol(:,:,1);
%        v = sol(:,:,2);

        % computes position x=z(s), i.e. u(z(s),s)=0
        % z(t(j))= x(col(t(j))
%        [m0,I]= min((u.^2)');
%        row = 1:size(u,1);
%        col = I;


        % position of the front
        z_i=load(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime +method+  step +  ".mat"), 'z').z;
        for i=1:length(ti)
            z((t_counter-1)*Nt+i)=z_i(i);
            t((t_counter-1)*Nt+i)=ti(i);
        end


        ci= load(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+ step +  ".mat"), 'c').c;


        % front velocity
        %c= ones(size(t));
        for i=1:length(ti)
            c((t_counter-1)*Nt+i)= ci(i);
        end




    end


    % position versus time
    set(0,'CurrentFigure',F2)
    hold all

    plot(z,t,'Color',color,'LineWidth', line_width)
     legend( '$\epsilon=0$','$\epsilon=0.05$', '$\epsilon=0.1$', 'Interpreter', 'latex'  )
    axis([-11,11,0,T])
    drawnow


    %I= find((t> 22) & (t<35) );
    %tp= t(I);
   % zp= z(I);


    % time versus front velocity
    set(0,'CurrentFigure',F1)
    hold all
    plot(t,c,'Color',color,'LineWidth', line_width)
    axis([0,T,-7,7])
     legend( '$\epsilon=0$','$\epsilon=0.05$', '$\epsilon=0.1$', 'Interpreter', 'latex','Location','southeast')
    drawnow 

    % position versus front velocity
    set(0,'CurrentFigure',F3)

    hold all
    plot(z,c,"Color",color,'LineWidth', line_width)

    axis([-11, 11, -7,7])
  
    drawnow 


end 


    set(0,'CurrentFigure',F3)
        plot( [-11,11], [r(1), r(1)],'k' )
    plot( [-11,11], [r(2), r(2)],'k' )
     legend( '$\epsilon=0$','$\epsilon=0.05$', '$\epsilon=0.1$','','', 'Interpreter', 'latex' ,'Location','southeast')
    axis([-11, 11, -7,7])
     drawnow

saveas(F1,[pwd + "/timevelocityex3.fig" ],'fig')
saveas(F1,[pwd + "/timevelocityex3.jpg" ],'jpg')
saveas(F1,[pwd + "/timevelocityex3.pdf" ],'pdf')

saveas(F2,[pwd + "/postimeex3.fig" ],'fig')
saveas(F2,[pwd + "/postimeex3.jpg" ],'jpg')
saveas(F2,[pwd + "/postimeex3.pdf" ],'pdf')

saveas(F3,[pwd + "/posvelocityex3.fig" ],'fig')
saveas(F3,[pwd + "/posvelocityex3.jpg" ],'jpg')
saveas(F3,[pwd + "/posvelocityex3.pdf" ],'pdf')


   set(0,'CurrentFigure',F3)
     legend( '$\epsilon=0$','$\epsilon=0.05$', '$\epsilon=0.1$','','', 'Interpreter', 'latex' ,'Location','northeast')
    axis([-9.5, 06, -4.5,-2.6])
     drawnow


saveas(F3,[pwd + "/posvelocityex3zoomin.fig" ],'fig')
saveas(F3,[pwd + "/posvelocityex3zoomin.jpg" ],'jpg')
saveas(F3,[pwd + "/posvelocityex3zoomin.pdf" ],'pdf')


end
    %%%%%%%%%%%%%


    xl=-15;
xr=15;

cbar=5; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

F4=figure();
line_width2=1.4;
 tiledlayout(3,3);
%figure();
epsilon=0.1;
%color= color_array(j,:); 

grid= "adaptivegrid";
T=41;
simulationtime= "simtime" +  num2str(T);
r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front
T0= 1/2*r3/cbar;
Tsteps= ceil(T/T0);
Nt=10;
t= linspace(0,Tsteps*T0 ,Tsteps*Nt);
t=zeros(Tsteps*Nt,1);
z= zeros(Tsteps*Nt,1);


z2=z;
 c= 0*z;

method_derivatives=3;
method="m3";
currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);
 z_prev= 0;
  ti_prev=0;

  dW=0;
   DW=true;
   dE=0;
   DE=true;
   dS=0;
   dN=0;
  

    for t_counter=1:Tsteps
    [t_counter, Tsteps]
        step = "s"+ num2str(t_counter);

       sol= load(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
       x=   load(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;


        u= sol(:,:,1);
        v= sol(:,:,2);
  
        % computes position x=z(s), i.e. u(z(s),s)=0
        % z(t(j))= x(col(t(j))
%        [m0,I]= min((u.^2)');
%        row = 1:size(u,1);
%        col = I;


        % position of the front
        z_i=load(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime +method+  step +  ".mat"), 'z').z;
        for i=1:length(ti)
            z((t_counter-1)*Nt+i)=z_i(i);
            t((t_counter-1)*Nt+i)=ti(i);
        end

        
        if (ti(1)>22) & (ti(end)<30) & DW
            if z_i(1) >z_prev
                dW= (t_counter-1)*Nt + 1;
                DW=false;
              %  set(0,'CurrentFigure',F4)
                nexttile(4)
                hold all
                              xlabel('$x$', 'Interpreter','latex')
                plot(x,u(1,:),'r','LineWidth', line_width2)
                plot(x,v(1,:),'b','LineWidth', line_width2)

            end

            for i=2:length(ti)
                if z_i(i)> z_i(i-1)
                    dW= (t_counter-1)*Nt + i;
                    DW=false;
                    %set(0,'CurrentFigure',F4)
                 
                     nexttile(4)
                        hold all
                                      xlabel('$x$', 'Interpreter','latex')
                    plot(x,u(i,:),'r','LineWidth', line_width2)
                    plot(x,v(i,:),'b','LineWidth', line_width2)
                end
            end
        end

        if (ti(1)>17) & (ti(end)<22) & DE
            if z_i(1) <z_prev
                dE= (t_counter-1)*Nt + 1;
                DE=false;
              %  set(0,'CurrentFigure',F4)
                nexttile(6)
                hold all
                              xlabel('$x$', 'Interpreter','latex')
                plot(x,u(1,:),'r','LineWidth', line_width2)
                plot(x,v(1,:),'b','LineWidth', line_width2)


            end

            for i=2:length(ti)
              
                if z_i(i)< z_i(i-1)
                    dE= (t_counter-1)*Nt + i;
                    DE=false;
                    %set(0,'CurrentFigure',F4)
                 
                     nexttile(6)
                        hold all
                          xlabel('$x$', 'Interpreter','latex')
                    plot(x,u(i,:),'r','LineWidth', line_width2)
                    plot(x,v(i,:),'b','LineWidth', line_width2)
                end
            end
        end

        if (ti(1)>20) & (ti(end)<25) 
            if (z_i(1)< 0) &  (z_prev>0)
                dS= (t_counter-1)*Nt + 1;
               % DE=false;
              %  set(0,'CurrentFigure',F4)
                nexttile(8)
                hold all
                xlabel('$x$', 'Interpreter','latex')
                plot(x,u(1,:),'r','LineWidth', line_width2)
                plot(x,v(1,:),'b','LineWidth', line_width2)

            end

            for i=2:length(ti)
                
                if (z_i(i)<0) &  (z_i(i-1) >0) 
                 
                    dS= (t_counter-1)*Nt + i;
                    %DE=false;
                    %set(0,'CurrentFigure',F4)
                 
                     nexttile(8)
          
                        hold all
                          xlabel('$x$', 'Interpreter','latex')
                    plot(x,u(i,:),'r','LineWidth', line_width2)
                    plot(x,v(i,:),'b','LineWidth', line_width2)
                end
            end
        end   

         if (ti(1)>25) & (ti(end)<32) 
            if (z_i(1)> 0) &  (z_prev<0)
                dN= (t_counter-1)*Nt + 1;
               % DE=false;
              %  set(0,'CurrentFigure',F4)
                nexttile(2)
                hold all
                xlabel('$x$', 'Interpreter','latex')
                plot(x,u(1,:),'r','LineWidth', line_width2)
                plot(x,v(1,:),'b','LineWidth', line_width2)

            end

            for i=2:length(ti)
                
                if (z_i(i)>0) &  (z_i(i-1) <0) 
                 
                    dN= (t_counter-1)*Nt + i;
                    %DE=false;
                    %set(0,'CurrentFigure',F4)
                 
                     nexttile(2)
                        hold all
                          xlabel('$x$', 'Interpreter','latex')
                    plot(x,u(i,:),'r','LineWidth', line_width2)
                    plot(x,v(i,:),'b','LineWidth', line_width2)
                end
            end
        end 


        ci= load(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+ step +  ".mat"), 'c').c;


        % front velocity
        %c= ones(size(t));
        for i=1:length(ti)
            c((t_counter-1)*Nt+i)= ci(i);
        end



        z_prev= z_i(end-1);
        ti_prev=ti(end-1);

    end
    

    nexttile(5)
    hold all
    color=[0.929 0.694 0.125];
    color=[ 0.635 0.078 0.184];
    plot(z,t,'Color',color,'LineWidth', line_width2)    
    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('time $s$','Interpreter','latex')
    %[t(dE),z(dE)]
    
 
    s = scatter(z(dE)-2,t(dE),'filled','SizeData',100,'MarkerFaceColor',[1 1 1]);
    alpha(s,.5);
    text(z(dE)-3,t(dE),'$A$','Interpreter','latex')

    s = scatter(z(dS)+1.5,t(dS)-0.5,'filled','SizeData',100,'MarkerFaceColor',[1 1 1]);
    alpha(s,.5);
    text(z(dS)+0.5,t(dS)-0.5,'$B$','Interpreter','latex')
    
    s = scatter(z(dW)+2.5,t(dW),'filled','SizeData',100,'MarkerFaceColor',[1 1 1]);
    alpha(s,.5);
    text(z(dW)+1,t(dW),'$C$','Interpreter','latex')
    
    s = scatter(z(dN)+1.5,t(dN),'filled','SizeData',100,'MarkerFaceColor',[1 1 1]);
    alpha(s,.5);
    text(z(dN)+0.5,t(dN),'$D$','Interpreter','latex')

     col= [1,0,0];
     plot(z(dE),t(dE),'o',...
         'MarkerSize',3,...
         'MarkerEdgeColor',col,...
         'MarkerFaceColor',col);
     col= [1,0,0];
     plot(z(dS),t(dS),'o',...
         'MarkerSize',3,...
         'MarkerEdgeColor',col,...
         'MarkerFaceColor',col);
     col= [1,0,0];
     plot(z(dW),t(dW),'o',...
         'MarkerSize',3,...
         'MarkerEdgeColor',col,...
         'MarkerFaceColor',col);
     col= [1,0,0];
     plot(z(dN),t(dN),'o',...
         'MarkerSize',3,...
         'MarkerEdgeColor',col,...
         'MarkerFaceColor',col);
 
    axis([-11,11,0,T])


    nexttile(6)
    %  legend('$u$','$v$','Interpreter','latex')



    text(-18,0.8,'$A$','Interpreter','latex')
    nexttile(8)
    text(-18,0.8,'$B$','Interpreter','latex')
    nexttile(4)
    text(-18,0.8,'$C$','Interpreter','latex')
    nexttile(2)
    text(-18,0.8,'$D$','Interpreter','latex')

saveas(F4,[pwd + "/frontprofile_ex3.fig" ],'fig')
saveas(F4,[pwd + "/frontprofile_ex3.jpg" ],'jpg')
saveas(F4,[pwd + "/frontprofile_ex3.pdf" ],'pdf')

    
    return


    epsilon=0.1;
    method_derivatives==3;
method="m3";
grid= "adaptivegrid";
T=40;
simulationtime= "simtime" +  num2str(T);
r2= 3;
r1= (xr-xl)-2*r2;  % tails
r3=2*sqrt(epsilon);  % interface of front
T0= 1/2*r3/cbar;
Tsteps= ceil(T/T0);
Nt=10;
t= linspace(0,Tsteps*T0 ,Tsteps*Nt);
t=zeros(Tsteps*Nt,1);
z= zeros(Tsteps*Nt,1);
currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);

   
    c= 0*z;
   

    for t_counter=1:Tsteps
    [t_counter, Tsteps]
        step = "s"+ num2str(t_counter);

%       sol= load(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
%       x=   load(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;

%        u = sol(:,:,1);
%        v = sol(:,:,2);

        % computes position x=z(s), i.e. u(z(s),s)=0
        % z(t(j))= x(col(t(j))
%        [m0,I]= min((u.^2)');
%        row = 1:size(u,1);
%        col = I;


        % position of the front
        z_i=load(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime +method+  step +  ".mat"), 'z').z;
        for i=1:length(ti)
                t((t_counter-1)*Nt+i)=ti(i);
            z((t_counter-1)*Nt+i)=z_i(i);

        end


        ci= load(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+ step +  ".mat"), 'c').c;


        % front velocity
        %c= ones(size(t));
        for i=1:length(ti)
            c((t_counter-1)*Nt+i)= ci(i);
        end


 

    end


    % position versus time
    set(0,'CurrentFigure',F2)
    hold all

    plot(z,t)
    
    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('time $s$','Interpreter','latex')

    axis([-11,11,0,T])
    drawnow



    % time versus front velocity
    set(0,'CurrentFigure',F1)
    hold all
    plot(t,c)
    xlabel('time $s$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')


    % position versus front velocity
    set(0,'CurrentFigure',F3)
  
    hold all
    plot(z,c)
    plot( [-11,11], [r(1), r(1)],'k' )
    plot( [-11,11], [r(2), r(2)],'k' )
    axis([-11, 11, -7,7])

    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')

 


    %%%%%%%%%%%%%



%%%%%%%%%%



%method_derivatives=2
method_derivatives= 2;
method = "m2";

%PDEsimulatonz00eps0.05adaptivegridm2simtime40
%PDEsimulatonz00eps0.05adaptivegridm2simtime40
%PDEsimulatonz00eps0.05adaptivegridm2simtime40
%PDEsimulatonz00eps0.05adaptivegridm2simtime40
%PDEsimulationz00eps0.05adaptivegridm2simtime40
currentdirectory = pwd;
subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);


b= 0
if b
    c_prev=0;
    ti_prev=0;
    for t_counter=1:Tsteps
        [t_counter, Tsteps]

        step = "s"+ num2str(t_counter);
              %PDEsimulaton_tz00eps0.05delta12adaptivegridsimtime40m2s1.mat
             % PDEsimulatonz00eps0.05delta12adaptivegridsimtime40m2s1.mat
              %PDEsimulatonz00eps0.05delta15adaptivegridsimtime40m2s1.mat
             % PDEsimulatonz00eps0.05delta15adaptivegridsimtime40m2s1.mat
              %PDEsimulatonz00eps0.05delta12adaptivegridsimtime40m2s1.mat
        sol= load(fullfile(subFolder, "PDEsimulaton" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
        x=   load(fullfile(subFolder, "PDEsimulaton_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulaton_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+ delta_str + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;



        u = sol(:,:,1);
        v = sol(:,:,2);

        % computes position x=z(s), i.e. u(z(s),s)=0
        % c(t(j))= x(col(t(j))
        [m0,I]= min((u.^2)');
        row = 1:size(u,1);
        col = I;


        % position of the front
        % z= ones(size(t));

        for i=1:length(ti)
            z((t_counter-1)*Nt+i)=x(col(i));
        end


        for i=1:length(ti)
           % z(i)=x(col(i));

            x_a=x(col(i));
            u_a= u(i,col(i));

            if u_a<0
                x_b=x(col(i)+1);
                u_b = u(i,col(i)+1);
            else
                x_b=x(col(i)-1);
                u_b = u(i,col(i)-1);
            end

            DW= (u_b-u_a)/(x_b-x_a);
            z2((t_counter-1)*Nt+i)= x_a-u_a/DW;
        end

        % numeric derivatives of solution
        dudx= zeros(size(u));
        dvdx = zeros(size(v));
        n=length(x) ;
        xd = diff([x(3),x,x(n-2)]);  % <-- Corrected
        for i=1:length(ti)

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

        dudt= zeros(size(u));
        dvdt = zeros(size(v));
        n=length(ti);
        td = diff([ti(3),ti,ti(n-2)]);  % <-- Corrected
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


        % front velocity
        ci= ones(size(ti));
        for i=1:length(ti)
            ci(i)= -dudt(i,col(i))/dudx(i,col(i));
        end

        c2=ones(size(ti));
        for i=1:length(ti)
            %   c(i)= -dudt(i,col(i))/dudx(i,col(i));

            if i>1 && i< length(ti)
                c2(i)= (z2((t_counter-1)*Nt+i+1)-z2((t_counter-1)*Nt+i-1))/(2*(ti(2)-ti(1)));
            end
        end

        % time versus front velocity
        set(0,'CurrentFigure',F1)
        hold all
        plot(ti(2:end-1),ci(2:end-1))
        plot([ti_prev ti(2)], [c_prev, ci(2)] )
        plot(ti(2:end-1),c2(2:end-1),'r')
        if t_counter>1
      
        
        end

        axis([0,T,-7,7])



        % position versus front velocity

        zi= z((t_counter-1)*Nt+1: t_counter*Nt );

        set(0,'CurrentFigure',F3)
        axis([-11, 11, -7,7])
        hold all
            plot(zi(2:end-1),c2(2:end-1),'r')
        if t_counter>1
           
            plot(zi(2:end-1),ci(2:end-1))
            plot([z((t_counter-1)*Nt -1) , zi(2) ], [c_prev, ci(2)]  )
        end

        c_prev= ci(end-1);
        ti_prev=ti(end-1);


    end


    % position versus time
    set(0,'CurrentFigure',F2)
    hold all
   
    plot(z,t)
    plot(z2,t,'r')
    axis([-11,11,0,T])
    drawnow


end
