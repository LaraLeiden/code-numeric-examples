
epsilon=0.1;

z0_values=load("z0_values.mat", "z0_values").z0_values;
T0_values = [ 60 100 70; 60 100 70];

% xl= -10;
% xr=22;

%profiles = VideoWriter.getProfiles()
% method for computing numeric derivatives of pde solution


%epsilon=0.1
a= z0_values(1,1);
T= T0_values(1,1);

grid="grid"+400;
simulationtime="simtime"+ num2str(T);
sol1=load( "PDEsimulation" +  "z0" + num2str(a)+  "eps" +  num2str(epsilon) + grid + simulationtime +   ".mat", "sol").sol;
x1=load( "PDEsimulation_x" +  "z0" + num2str(a)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "x").x;
t1=load( "PDEsimulation_t" +  "z0" + num2str(a)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "t").t;
pdedata_eps1_z1=load("frontpositionz0"+ num2str(a)+"eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime1=load("frontvelocityz0"+ num2str(a)+"eps0.1grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

b= z0_values(1,2);
T= T0_values(1,2);
grid="grid"+400;
simulationtime="simtime"+ num2str(T);
sol2=load( "PDEsimulation" +  "z0" + num2str(b)+  "eps" +  num2str(epsilon) + grid + simulationtime +   ".mat", "sol").sol;
x2=load( "PDEsimulation_x" +  "z0" + num2str(b)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "x").x;
t2=load( "PDEsimulation_t" +  "z0" + num2str(b)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "t").t;
pdedata_eps1_z2=load("frontpositionz0"+ num2str(b)+"eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime2=load("frontvelocityz0"+ num2str(b)+  "eps0.1grid400simtime"+num2str(T)+".mat", "z_prime").z_prime;

T= T0_values(1,3);
z0=5.5;
grid="grid"+400;
simulationtime="simtime"+ num2str(T);
sol3=load( "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + simulationtime +   ".mat", "sol").sol;
x3=load( "PDEsimulation_x" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "x").x;
t3=load( "PDEsimulation_t" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) +  grid + simulationtime + ".mat", "t").t;
pdedata_eps1_z3= load("frontpositionz05.5eps0.1grid400simtime"+num2str(T)+".mat","z").z;
pdedata_eps1_z_prime3= load("frontvelocityz05.5eps0.1grid400simtime"+num2str(T)+".mat","z_prime").z_prime;



filename='animation_ex1'+  "eps" +  num2str(epsilon);
movieWriter= VideoWriter(filename,'Motion JPEG AVI');
movieWriter.FrameRate=40;
movieWriter.Quality = 85;
open(movieWriter);


F=figure();
%currentdirectory = pwd;
%subFolder = fullfile(currentdirectory, "PDEsimulation" +  "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + grid + method+ simulationtime);

u1 = sol1(:,:,1);
v1 = sol1(:,:,2);
u2 = sol2(:,:,1);
v2 = sol2(:,:,2);
u3 = sol3(:,:,1);
v3 = sol3(:,:,2);

hold all

axis([-2,3,-1.5,1.5])

% plot(x,u(1,:),'r')
% plot(x,v(1,:),'b')

index1 = find(pdedata_eps1_z1<0,1);
index2= find(pdedata_eps1_z2>0.5,1);
% a=pdedata_eps1_z1(index);
% plot(pdedata_eps1_z1,20+t-t(index),'Color',color2,'LineWidth', line_width)

Nt=30;
T=45;

color1=[0.8500, 0.3250, 0.0980];
color2=[0, 0.4470, 0.7410];

for i=7*Nt:T*Nt
    clf
    hold on

    plot(x1,u1(1,:),'--','Color',color1)
    plot(x1,v1(1,:),'--','Color',color2)
    plot(x2,u2(end,:),'--','Color',color1)
    plot(x2,v2(end,:),'--','Color',color2)


    plot(x1,u1(index1+i-20*Nt,:),'r')
    plot(x1,v1(index1+i-20*Nt,:),'b')

    plot(x2,u2(index2+i-25*Nt,:),'r')
    plot(x2,v2(index2+i-25*Nt,:),'b')

    plot(x3,u3(i,:),'r')
    plot(x3,v3(i,:),'b')
    axis([-2,3,-1.5,1.5])
    movie(1+i-7*Nt) = getframe(F);

end

%https://github.com/clum/MatlabLum/blob/main/SDK/Misc/MakeMovieVectorFramesSameSize.m
%movie=MakeMovieVectorFramesSameSize(movie);

writeVideo(movieWriter,movie) ;
close(movieWriter) ;