function visualize_data_ex2bf(c0_values,T_values)

hat_tau = 1;
gamma=0.2;
z0=0; % position of U_0
epsilon=0.1;
delta =12;
delta_str="delta"+ num2str(delta);
alpha=2.5;

F1= figure(); % time versus front velocity
F2= figure(); % position verus time
F3= figure(); % position versus velocity
line_width=1.4;

r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);


tmax=6;
Rt=100;
c_limit=r(3);
M=150000;
seed1=93177387; %moves to negative stable speed when M=1500000

delayeq_data1=load( "delaysol_lin"  + "c0"+ num2str(c_limit,5) +  "M" + num2str(M)+ "R" + num2str(Rt)+ "tmax" + num2str(tmax)  + "seed" + num2str(seed1)  + "left" + ".mat", "grid" ).grid;


seed2=95487421; % moves to positive stable speed when M=1500000
delayeq_data2=load( "delaysol_lin"  + "c0"+ num2str(c_limit,5) +  "M" + num2str(M)+ "R" + num2str(Rt) + "tmax" + num2str(tmax) + "seed" + num2str(seed2)  + "right" + ".mat", "grid" ).grid;


color=[0.929 0.694 0.125];

set(0,'CurrentFigure',F1)
hold all

plot(delayeq_data1(1,:), delayeq_data1(3,:),'Color',color,'LineWidth',line_width)
plot(delayeq_data2(1,:), delayeq_data2(3,:),'Color',color,'LineWidth',line_width)

set(0,'CurrentFigure',F2)
hold all

plot(delayeq_data1(2,:), delayeq_data1(1,:),'Color',color,'LineWidth',line_width)
plot(delayeq_data2(2,:), delayeq_data2(1,:),'Color',color,'LineWidth',line_width)
set(0,'CurrentFigure',F3)
hold all

plot(delayeq_data1(2,:), delayeq_data1(3,:),"Color",color,'LineWidth',line_width)
plot(delayeq_data2(2,:), delayeq_data2(3,:),"Color",color,'LineWidth',line_width)



xl=-15;
xr=15;

cbar=5; % upper bar for front velocity.
% indicates when/how often the grid has to be adapted due to the front
% travelling

color_array= [0.5 0.5 0.2; 0 1 0; 1 0 1; 0 0 1; 0.635 0.078 0.184; 1 0 0 ];


color_array=get(gca,'colororder')

color_array= [0.9 0.1 0.2; 0.7 0.1 0.2; 0.6 0.1 0.2; 0.4 0.6 0.1; 0.2 0.6 0.1; 0.2 0.7 0.1; 0.1 0.7 0.1 ];

for j=1:length(c0_values)

    c0=c0_values(j);
    color= color_array(j,:);

    grid= "adaptivegrid";
    T=T_values(j);
    T2=5;
    simulationtime= "simtime" +  num2str(T);
    r2= 3;
    r1= (xr-xl)-2*r2;  % tails
    r3=2*sqrt(epsilon);  % interface of front
    T0= 1/2*r3/cbar;
    Tsteps= ceil(T2/T0);
    Nt=10;
    t= linspace(0,Tsteps*T0 ,Tsteps*Nt);
    t=zeros(Tsteps*Nt,1);
    z= zeros(Tsteps*Nt,1);


    z2=z;

    method_derivatives=2;
    method="m2";
    currentdirectory = pwd;
    subFolder = fullfile(currentdirectory, "PDEsimulation" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);


    c= 0*z;
    c_prev=0;
    ti_prev=0;
    for t_counter=1:Tsteps
        [t_counter, Tsteps]
        step = "s"+ num2str(t_counter);

        %       sol= load(fullfile(subFolder, "PDEsimulation" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+  step +  ".mat"), 'sol').sol;
        %       x=   load(fullfile(subFolder, "PDEsimulation_x" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'x').x;
        ti =  load(fullfile(subFolder, "PDEsimulation_t" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime+ method +  step +  ".mat"), 'ti').ti;

        %        u = sol(:,:,1);
        %        v = sol(:,:,2);

        % computes position x=z(s), i.e. u(z(s),s)=0
        % z(t(j))= x(col(t(j))
        %        [m0,I]= min((u.^2)');
        %        row = 1:size(u,1);
        %        col = I;


        % position of the front
        z_i=load(fullfile(subFolder, "frontposition"  +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) +  grid + simulationtime +method+  step +  ".mat"), 'z').z;



        for i=1:length(ti)
            t((t_counter-1)*Nt+i)=ti(i);
            z((t_counter-1)*Nt+i)=z_i(i);
        end

        % [ti'  t(((t_counter-1)*Nt+1):((t_counter-1)*Nt+length(ti)))]
        ci= load(fullfile(subFolder, "frontvelocity" +  "c0" + num2str(c0)+  "eps" +  num2str(epsilon) + grid + simulationtime + method+ step +  ".mat"), 'c').c;


        % front velocity
        %c= ones(size(t));
        for i=1:length(ti)
            c((t_counter-1)*Nt+i)= ci(i);
        end

        % time versus front velocity
        set(0,'CurrentFigure',F1)
        hold all
        plot(ti(2:end-1),ci(2:end-1),'Color',color,'LineWidth',line_width)
        if t_counter>1
            plot([ti_prev ti(2)], [c_prev, ci(2)],'Color',color,'LineWidth',line_width)
        end

        % position versus front velocity



        set(0,'CurrentFigure',F3)
        %  axis([-11, 11, -7,7])
        hold all
        plot(z_i(2:end-1),ci(2:end-1),'Color',color,'LineWidth',line_width)
        if t_counter>1
            plot([z((t_counter-1)*Nt -1) , z_i(2) ], [c_prev, ci(2)] ,'Color',color,'LineWidth',line_width )
        end



        c_prev= ci(end-1);
        ti_prev=ti(end-1);

    end


    % position versus time
    set(0,'CurrentFigure',F2)
    hold all

    plot(z,t,'Color',color,'LineWidth',line_width)

    axis([-11,11,0,T2])
    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('time $s$','Interpreter','latex')
    legend('$\epsilon=0$','','$\epsilon=0.1$','','Interpreter','latex','Location','southeast')

    drawnow


    % time versus front velocity
    set(0,'CurrentFigure',F1)
    hold all
    %  plot(t,c,'Color',color)
    axis([0,T2,-7,7])
    plot( [0,T2], [r(1), r(1)],'k' )
    plot( [0,T2], [r(2), r(2)],'k' )
    % plot( [0,T2], [r(3), r(3)],'--k' )
    xlabel('time $s$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')
    legend('$\epsilon=0$','','$\epsilon=0.1$','','Interpreter','latex','Location','northwest')
    drawnow

    % position versus front velocity
    set(0,'CurrentFigure',F3)

    hold all
    %plot(z,c,"Color",color)
    plot( [-11,11], [r(1), r(1)],'k' )
    plot( [-11,11], [r(2), r(2)],'k' )
    %  plot( [-11,11], [r(3), r(3)],'--k' )
    axis([- 6, 6, -7,7])

    xlabel('front position $z(s)$', 'Interpreter','latex')
    ylabel('front velocity $z^\prime(s)$','Interpreter','latex')
    legend('$\epsilon=0$','','$\epsilon=0.1$','','Interpreter','latex','Location','southeast')
    drawnow

end

saveas(F1,[pwd + "/timevelocityex2b.fig" ],'fig')
saveas(F1,[pwd + "/timevelocityex2b.jpg" ],'jpg')
saveas(F1,[pwd + "/timevelocityex2b.pdf" ],'pdf')

saveas(F2,[pwd + "/postimeex2b.fig" ],'fig')
saveas(F2,[pwd + "/postimeex2b.jpg" ],'jpg')
saveas(F2,[pwd + "/postimeex2b.pdf" ],'pdf')

saveas(F3,[pwd + "/posvelocityex2b.fig" ],'fig')
saveas(F3,[pwd + "/posvelocityex2b.jpg" ],'jpg')
saveas(F3,[pwd + "/posvelocityex2b.pdf" ],'pdf')



end