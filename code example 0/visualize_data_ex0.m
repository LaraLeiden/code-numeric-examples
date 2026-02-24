function visualize_data_ex0(f2,x,v,q)
alpha= 0.5 ;
gamma= 0.2;
hat_tau=1;

xl =-10;
xr= 25;

fig= figure();
hold all
set(0,'CurrentFigure',fig)

line_width=1.4;
plot(x,f2(x),  'LineWidth',line_width)
plot(x,v+1,  'LineWidth',line_width)
plot(x,q,  'LineWidth',line_width)
legend('$f_2$','$v_b^-(.;0)+1$', '$q_b^-(.;0)$','','','Interpreter','latex')
axis([-10,20,-0.25,0.25])
xlabel("$x$", "Interpreter", "latex" )
drawnow

saveas(fig,[pwd + "/inhomogeneityex0.fig" ],'fig')
saveas(fig,[pwd + "/inhomogeneityex0.jpg" ],'jpg')
saveas(fig,[pwd + "/inhomogeneityex0.pdf" ],'pdf')


F1= figure(); % time versus front velocity
xlabel("time $s$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )

F2= figure(); % position verus time
xlabel("position $z(s)$", "Interpreter", "latex" )
ylabel("time $s$", "Interpreter", "latex" )

F3= figure(); % position versus velocity
xlabel("position $z(s)$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )

drawlevelsets=false;
if drawlevelsets
F4=figure(); % contour plots level sets
hold all
axis([-10,20,0,24])
xlabel("$x$", "Interpreter", "latex" )
ylabel("$s$", "Interpreter", "latex" )
end


r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);
c_limit= r(3);

z0= -2.5;
tmax= 25;
Rt=30;
M=150000;
M=100000;

seed = 9975;

delayeq_data=load( "delaysol_lin"  + "z0"+ num2str(z0) +  "M" + num2str(M)+ "R" + num2str(Rt) + "tmax" + num2str(tmax) + "seed" + num2str(seed)  + ".mat", "grid" ).grid;
delayeq_datav3=load("delaysol_linv3z0-2.5tmax23.mat","grid").grid;
z1=16;
t1=23;
T=tmax;

color=[0.929 0.694 0.125];

set(0,'CurrentFigure',F1)
hold all

line_width=1.4;
plot(delayeq_data(1,:), delayeq_data(3,:),'Color',color,'LineWidth',line_width)
plot( [0,tmax], [c_limit, c_limit],'k' )
axis([0,t1,0.7,1.05])

set(0,'CurrentFigure',F2)
hold all

plot(delayeq_data(2,:), delayeq_data(1,:),'Color',color,'LineWidth',line_width)

set(0,'CurrentFigure',F3)
hold all

plot(delayeq_data(2,:), delayeq_data(3,:),"Color",color,'LineWidth',line_width)
plot(delayeq_datav3(2,:), delayeq_datav3(3,:),"--r",'LineWidth',line_width)
plot( [z0,z1], [c_limit, c_limit],'k' )
axis([z0, z1, 0.7,1.05])


xl=-15;
xr=15;

cbar=1; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

color_array= [1 0 0; 1 0 1;  0.635 0.078 0.184; 0 0 1];
epsilon_values=[0.025,0.05,0.1,0.2];


for j=1:length(epsilon_values)

    epsilon=epsilon_values(j);
    color= color_array(j,:);

    grid= "adaptivegrid";

    T=24;


    simulationtime= "simtime" +  num2str(T);
    r2= 3;
    r1= (xr-xl)-2*r2;  % tails
    r3=2*sqrt(epsilon);  % interface of front
    T0= 1/2*r3/cbar;
    Tsteps= ceil(T/T0);
    Nt=max(20,20*T0);
    t= linspace(0,Tsteps*T0 ,Tsteps*Nt);
    z= zeros(Tsteps*Nt,1);


    r= roots([1,0,-1+ epsilon*alpha,epsilon*gamma] );
    ul= min(r);
    ur=max(r);

    z2=z;

    method="m3";
    currentdirectory = pwd;
    subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);


    c= 0*z;

    for t_counter=1:Tsteps
        [t_counter, Tsteps]
        step = "s"+ num2str(t_counter);

        %       sol= load(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + delta_str + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
        %       x=   load(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)+delta_str + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;

        %        u = sol(:,:,1);
        %        v = sol(:,:,2);

        % position of the front
        z_i=load(fullfile(subFolder, "frontposition"  +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime +method+  step +  ".mat"), 'z').z;
        for i=1:length(ti)
            z((t_counter-1)*Nt+i)=z_i(i);
        end

        ci= load(fullfile(subFolder, "frontvelocity" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+ step +  ".mat"), 'c').c;

        % front velocity
        for i=1:length(ti)
            c((t_counter-1)*Nt+i)= ci(i);
        end


      
        if (epsilon == 0.1) && drawlevelsets


            sol= load(fullfile(subFolder, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon)  + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
            x=   load(fullfile(subFolder, "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x').x;
            ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;
            u = sol(:,:,1);
            v = sol(:,:,2);

            set(0,'CurrentFigure',F4)
            hold all
            [X,Y] = meshgrid(x,ti');

            levelsets=[ur-0.06, ur-0.04, ur-0.02,  ur, ur+0.02, ur+0.04, ur+0.06];
            L= length(levelsets);
            for m=1:L
                if levelsets(m)==ur
                    contour(X,Y,v,[levelsets(m),levelsets(m)],'--','Color', [0.5+0.5*cos(2*m/L), 0,0.5+0.5*sin(m/L)] )
                else
                    contour(X,Y,v,[levelsets(m),levelsets(m)],'Color', [0.5+0.5*cos(2*m/L), 0,0.5+0.5*sin(m/L)] )
                end
            end

            levelsets=[ul-0.06, ul-0.04, ul-0.02,  ul, ul+0.01 ul+0.02, ul+0.04, ul+0.06];
            L= length(levelsets);
            for m=1:L
                if levelsets(m)==ul

                    contour(X,Y,v,[levelsets(m),levelsets(m)],'--','Color', [0.5+0.5*cos(2*m/L), 0.5+0.5*sin(m/L),0] )
                else

                    contour(X,Y,v,[levelsets(m),levelsets(m)],'Color', [0.5+0.5*cos(2*m/L), 0.5+0.5*sin(m/L),0] )
                end

            end



            drawnow


        end


    end


    line_width=1.4;
    % position versus time
    set(0,'CurrentFigure',F2)
    hold all


    plot(z,t,'Color',color,'LineWidth',line_width)
    axis([z0,z1,0,T])
    drawnow


    % time versus front velocity
    set(0,'CurrentFigure',F1)
    hold all
    plot(t,c,'Color',color,'LineWidth',line_width)
    legend('$\epsilon=0$', '', '$\epsilon= 0.025$', '$\epsilon= 0.05$', '$\epsilon=0.1$','$\epsilon=0.2$', 'Interpreter','latex')

    %axis([0,T,0.7,1.05])
    drawnow

    % position versus front velocity
    set(0,'CurrentFigure',F3)

    hold all
    plot(z,c,"Color",color,'LineWidth',line_width)
    % axis([z0, z1, 0.7,1.05])
    legend('$\epsilon=0$', '$\epsilon=0$', '', '$\epsilon= 0.025$', '$\epsilon= 0.05$', '$\epsilon=0.1$','$\epsilon=0.2$', 'Interpreter','latex')
    drawnow





end


saveas(F1,[pwd + "/timevelocityex0.fig" ],'fig')
saveas(F1,[pwd + "/timevelocityex0.jpg" ],'jpg')
saveas(F1,[pwd + "/timevelocityex0.pdf" ],'pdf')

saveas(F2,[pwd + "/postimeex0.fig" ],'fig')
saveas(F2,[pwd + "/postimeex0.jpg" ],'jpg')
saveas(F2,[pwd + "/postimeex0.pdf" ],'pdf')

saveas(F3,[pwd + "/posvelocityex0.fig" ],'fig')
saveas(F3,[pwd + "/posvelocityex0.jpg" ],'jpg')
saveas(F3,[pwd + "/posvelocityex0.pdf" ],'pdf')


if drawlevelsets
    saveas(F4,[pwd + "/contourvex0.fig" ],'fig')
    saveas(F4,[pwd + "/contourvex0.jpg" ],'jpg')
    saveas(F4,[pwd + "/contourvex0.pdf" ],'pdf')
end

end
