function visualize_data_ex1v3(posSF,z0_values,T0_values)
alpha= -2 ;
gamma= -0.2;
hat_tau=1;

SF1= posSF(1);
SF2=posSF(2);

f2=@(x) 0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
    + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);

xr=15;
q=load( "qb" + "xr" + num2str(xr) + ".mat", "q").q;
v=load( "vb" + "xr" + num2str(xr) + ".mat", "v").v;
x=load( "xb" + "xr" + num2str(xr) + ".mat", "x").x;


fig=figure();
hold all

line_width=1.4;
color= 0.4*[1,1,1];
plot([-7,4],gamma/alpha*[1,1],"k--",'Color',color)
plot([SF1,SF1], [-0.5,0.5],'--','Color',color)
plot([SF2,SF2], [-0.5,0.5],'--','Color',color)


plot(x,f2(x),'Color',[0,0.447,0.741],'LineWidth', line_width)
plot(x,v+1,'Color',[0.85,0.325,0.098],'LineWidth', line_width)
plot(x,q,'Color',[0.929,0.694,0.125],'LineWidth', line_width)
for i=1:length(posSF)

    col= [1,0,0];
    plot(posSF(i), gamma/alpha ,'o',...
        'MarkerSize',3,...
        'MarkerEdgeColor',col,...
        'MarkerFaceColor',col);
end
axis([-7,4,-0.3,0.5])
%legend('$\epsilon=0$', '', '$\epsilon= 0.025$', '$\epsilon= 0.05$', '$\epsilon=0.1$','$\epsilon=0.2$', 'Interpreter','latex')
legend('','','', '$f_2$','$v_b^-(.;0)+1$', '$q_b^-(.;0)$','','','Interpreter','latex')
%saveas(fig0,[pwd +  "/vqplane" + "c0" + num2str(c0) + "d" + num2str(q2-q1)+ ".fig" ],'fig')
saveas(fig,[pwd + "/bounded_solex1.fig" ],'fig')
saveas(fig,[pwd + "/bounded_solex1.jpg" ],'jpg')
saveas(fig,[pwd + "/bounded_solex1.pdf" ],'pdf')


z0=posSF(1)-0.001;
delayeqdata1=load("delaysol_linz0"+ num2str(z0) + "M100000R30tmax80seed97796left.mat","grid").grid;
z0=posSF(1)+0.001;
delayeqdata2=load("delaysol_linz0" + num2str(z0)+ "M100000R30tmax80seed33218right.mat","grid").grid;
delayeqdata3=load("delaysol_linz05.5M100000R30tmax80seed87293left.mat","grid").grid;


%epsilon=0.05
a= z0_values(2,1);
T = T0_values(2,1);


pdedata_eps05_z1=load("frontpositionz0"+  num2str(a)+ "eps0.05grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps05_z_prime1=load("frontvelocityz0"+ num2str(a) +"eps0.05grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

b=z0_values(2,2);
T= T0_values(2,2);
pdedata_eps05_z2=load("frontpositionz0"+ num2str(b)+ "eps0.05grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps05_z_prime2=load("frontvelocityz0"+ num2str(b)+ "eps0.05grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

T= T0_values(2,3);
pdedata_eps05_z3=load("frontpositionz05.5eps0.05grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps05_z_prime3=load("frontvelocityz05.5eps0.05grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;


%epsilon=0.1
a= z0_values(1,1);
T= T0_values(1,1);
pdedata_eps1_z1=load("frontpositionz0"+ num2str(a)+"eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime1=load("frontvelocityz0"+ num2str(a)+"eps0.1grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

b= z0_values(1,2);
T= T0_values(1,2);
pdedata_eps1_z2=load("frontpositionz0"+ num2str(b)+"eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime2=load("frontvelocityz0"+ num2str(b)+  "eps0.1grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

T= T0_values(1,3);
pdedata_eps1_z3= load("frontpositionz05.5eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime3= load("frontvelocityz05.5eps0.1grid400simtime"+num2str(T)+".mat","z_prime").z_prime;


line_width1=1.4;
line_width2=1.4;
line_width3=1.4;
line_width4=1.4;

%%%%%%%%
F=figure(); %figure 1
hold all
color1=[0.929 0.694 0.125];
color2=[0.635 0.078 0.184];
color3=[1,0,1];


% plot(delayeqdata1(2,:),delayeqdata1(3,:),'Color',color1)
plot(delayeqdata2(2,:),delayeqdata2(3,:),'Color',color1,'LineWidth', line_width)
% plot(delayeqdata3(2,:),delayeqdata3(3,:),'Color',color1)

%plot(x, 3/sqrt(2)*(2*q-0.2));

line_width=line_width1;
plot(pdedata_eps05_z2,pdedata_eps05_z_prime2,'Color',color3,'LineWidth', line_width)


%plot(pdedata_eps1_z1,pdedata_eps1_z_prime1,'Color',color2,'LineWidth', line_width)
plot(pdedata_eps1_z2,pdedata_eps1_z_prime2,'Color',color2,'LineWidth', line_width)
% plot(pdedata_eps1_z3,pdedata_eps1_z_prime3,'Color',color2,'LineWidth', line_width)


plot([ SF1 ,SF1] ,[-0.4,0.1],'--k' )
plot([ SF2 ,SF2 ] ,[-0.4,0.1] ,'--k')
plot([-8,8],[0,0],'k')

axis([0.2,1,-0.01,0.05])
xlabel('front position $z(s)$', 'Interpreter','latex')
ylabel('front velocity $z^\prime(s)$','Interpreter','latex')
legend('$\epsilon=0$', '$\epsilon=0.05$','$\epsilon=0.1$','Interpreter','latex')


saveas(F,[pwd + "/posvelocitya.fig" ],'fig')
saveas(F,[pwd + "/posvelocitya.jpg" ],'jpg')
saveas(F,[pwd + "/posvelocitya.pdf" ],'pdf')


%%%%%%%
F=figure(); %figure 2
hold all

line_width=line_width2;

plot([0.2,1],[0,0],'k')
plot([ SF1 ,SF1 ] ,[-80,80] ,'--k')
plot([ SF2 ,SF2 ] ,[-80,80] ,'--k')


index = find(delayeqdata2(2,:)>0.5,1);
t=delayeqdata2(1,:);
a=delayeqdata2(1,index);
% plot(delayeqdata1(2,:),delayeqdata1(1,:),'Color',color1)
plot(delayeqdata2(2,:),t-t(index),'Color',color1,'LineWidth', line_width)
%plot(delayeqdata3(2,:),delayeqdata3(1,:),'Color',color1)

T= T0_values(1,2);
Nt=30*T;
t= linspace(0,T,Nt);

index = find(pdedata_eps1_z2>0.5,1);
a=pdedata_eps1_z2(index);
%plot(pdedata_eps1_z1,t,'Color',color2,'LineWidth', line_width)

plot(pdedata_eps1_z2,t-t(index),'Color',color2,'LineWidth', line_width)
%plot(pdedata_eps1_z3,t,'Color',color2,'LineWidth', line_width)

plot(0.5,0,'o',...
    'MarkerSize',3,...
    'MarkerEdgeColor','k',...
    'MarkerFaceColor','k');

xlabel('front position z(s)','Interpreter','latex')
ylabel('time $s$','Interpreter','latex')
legend('','','','$\epsilon=0$', '$\epsilon=0.1$', 'Interpreter','latex','Location','southeast')
axis([0.2,1,-20,30])


saveas(F,[pwd + "/timepositiona.fig" ],'fig')
saveas(F,[pwd + "/timepositiona.jpg" ],'jpg')
saveas(F,[pwd + "/timepositiona.pdf" ],'pdf')




%%%%%%

F=figure(); %figure 3
hold all
line_width=line_width3;
plot(delayeqdata1(2,:),delayeqdata1(3,:),'Color',color1,'LineWidth', line_width)
plot(delayeqdata2(2,:),delayeqdata2(3,:),'Color',color1,'LineWidth', line_width)
plot(delayeqdata3(2,:),delayeqdata3(3,:),'Color',color1,'LineWidth', line_width)



plot(pdedata_eps05_z1,pdedata_eps05_z_prime1,'Color',color3,'LineWidth', line_width)
plot(pdedata_eps05_z2,pdedata_eps05_z_prime2,'Color',color3,'LineWidth', line_width)
plot(pdedata_eps05_z3,pdedata_eps05_z_prime3,'Color',color3,'LineWidth', line_width)

plot(pdedata_eps1_z1,pdedata_eps1_z_prime1,'Color',color2,'LineWidth', line_width)
plot(pdedata_eps1_z2,pdedata_eps1_z_prime2,'Color',color2,'LineWidth', line_width)
plot(pdedata_eps1_z3,pdedata_eps1_z_prime3,'Color',color2,'LineWidth', line_width)


%stationary fronts
plot([ SF1 ,SF1] ,[-0.4,0.1],'--k' )
plot([ SF2, SF2 ] ,[-0.4,0.1] ,'--k')
plot([-8,8],[0,0],'k')
axis([-4,4,-0.4,0.1])
xlabel('front position $z(s)$','Interpreter','latex')
ylabel('front velocity $z^\prime(s)$','Interpreter','latex')
legend('$\epsilon=0$','','','$\epsilon=0.05$','','','$\epsilon=0.1$','','','Interpreter','latex')
saveas(F,[pwd + "/posvelocityb.fig" ],'fig')
saveas(F,[pwd + "/posvelocityb.jpg" ],'jpg')
saveas(F,[pwd + "/posvelocityb.pdf" ],'pdf')


%%%%%
F=figure(); %figure 4
hold all

line_width=line_width4;
% shift data using translation symmetry in time
index = find(delayeqdata1(2,:)<0,1);
t=delayeqdata1(1,:);
a=delayeqdata1(1,index);
plot(delayeqdata1(2,:),20+t-t(index),'Color',color1,'LineWidth', line_width)

index = find(delayeqdata2(2,:)>0.5,1);
t=delayeqdata2(1,:);
a=delayeqdata2(1,index);
plot(delayeqdata2(2,:),25+t-t(index),'Color',color1,'LineWidth', line_width)

index = find(delayeqdata3(2,:)>3,1);
t=delayeqdata3(1,:);
a=delayeqdata3(1,index);
plot(delayeqdata3(2,:),t-t(index),'Color',color1,'LineWidth', line_width)


T= T0_values(1,1);
Nt=30*T;
t= linspace(0,T,Nt);
index = find(pdedata_eps1_z1<0,1);
a=pdedata_eps1_z1(index);
plot(pdedata_eps1_z1,20+t-t(index),'Color',color2,'LineWidth', line_width)
T= T0_values(1,2);
Nt=30*T;
t= linspace(0,T,Nt);
index = find(pdedata_eps1_z2>0.5,1);
a=pdedata_eps1_z2(index);
plot(pdedata_eps1_z2,25+t-t(index),'Color',color2,'LineWidth', line_width)
T= T0_values(1,3);
Nt=30*T;
t= linspace(0,T,Nt);
index = find(pdedata_eps1_z3<3,1);
a=pdedata_eps1_z3(index);
plot(pdedata_eps1_z3,t,'Color',color2,'LineWidth', line_width)

plot(0.5,25,'o',...
    'MarkerSize',3,...
    'MarkerEdgeColor','k',...
    'MarkerFaceColor','k');
plot(0,20,'o',...
    'MarkerSize',3,...
    'MarkerEdgeColor','k',...
    'MarkerFaceColor','k');
plot([ SF1 ,SF1 ] ,[0,80] ,'--k')
plot([ SF2 ,SF2 ] ,[0,80] ,'--k')
xlabel('front position $z(s)$', 'Interpreter','latex')
ylabel('time $s$','Interpreter','latex')

axis([-2,3,0,50])

legend('$\epsilon=0$','','','$\epsilon=0.1$','','','','Interpreter','latex')

saveas(F,[pwd + "/timepositionb.fig" ],'fig')
saveas(F,[pwd + "/timepositionb.jpg" ],'jpg')
saveas(F,[pwd + "/timepositionb.pdf" ],'pdf')

end
