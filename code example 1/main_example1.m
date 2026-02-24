% code for example 1 for article:
% Travelling front solutions in a spatially heterogeneous reaction-diffusion system
% https://arxiv.org/abs/2507.21797
% contact: l.a.van.vianen@gmail.com

% the code is designed in a way to regularly save intermediate results, so
% that it is not needed to run the code from scratch if a runtime crash occurs

alpha= -2 ;
gamma= -0.2;
hat_tau=1;

format long
posSF=SF_positions_singular_limit;
z0=posSF(1);
disp("singular limit positions of stationary fronts: ")
disp(posSF) 


B=true;
if B 
epsilon_values=[0.1, 0.05];
z0_values= zeros(length(epsilon_values),3);
T_values = [ 60 100 70; 60 100 70];

for i=1:length(epsilon_values)
   
    epsilon=epsilon_values(i);

    % generate initial conditions for three simulations:
    % (1) front moving away from unstable stationary front to the left
    % (2) front moving away from unstable stationary front to the right
    % (3) front with initial condition z0=5.5 converging to stable stationary
    % front in forward time
   
   disp("generate initial condition for fronts moving away from unstable stationary front, epsilon: " +  num2str(epsilon))
   z0=posSF(1);  
   [z0a,z0b]= find_stationary_frontf(z0,epsilon);
     
 
    disp("simulate pde, epsilon: " + num2str(epsilon) + ", front moving away from unstable stationary front to left" )
    a= load( "unstable"+ "SFz0" + "a" +  "eps" +  num2str(epsilon) + ".mat", "z0a").z0a;
    x0=   load(  "unstableSFx" + "a"+ "z0" + num2str(a)+  "eps" +  num2str(epsilon) + ".mat", "x").x;
    ppu=  load(  "unstableSFu" + "a" + "z0" + num2str(a)+  "eps" +  num2str(epsilon) + ".mat", "ppu").ppu;
    ppv=  load(  "unstableSFv" + "a"+  "z0" + num2str(a)+  "eps" +  num2str(epsilon) + ".mat", "ppv").ppv;
    u0=ppval(ppu,x0);
    v0=ppval(ppv,x0); 
    T= T_values(i,1);
    simulate_pde_ex1f(u0,v0,x0,a,T,epsilon)

    disp("simulate pde, epsilon: " + num2str(epsilon) + ", front moving away from unstable stationary front to right, approching stable stationary front from the left"  )
    b= load( "unstable"+ "SFz0" + "b" +  "eps" +  num2str(epsilon) + ".mat", "z0b").z0b;
    x0=   load(  "unstableSFx" + "b"+ "z0" + num2str(b)+  "eps" +  num2str(epsilon) + ".mat", "x").x;
    ppu=  load(  "unstableSFu" + "b" + "z0" + num2str(b)+  "eps" +  num2str(epsilon) + ".mat", "ppu").ppu;
    ppv=  load(  "unstableSFv" + "b"+  "z0" + num2str(b)+  "eps" +  num2str(epsilon) + ".mat", "ppv").ppv;
    u0=ppval(ppu,x0);
    v0=ppval(ppv,x0);
    T= T_values(i,2);
 
    simulate_pde_ex1f(u0,v0,x0,b,T,epsilon)

    
    disp("generate initial condition for front approaching stable stationary front from the right, epsilon: "  + num2str(epsilon))
    z0=5.5;
    xl= -15;
    xr=15;
    x0 = linspace(xl,xr,100*(xr-xl));
    g=const_coeff_front(alpha,gamma,hat_tau,epsilon,z0,x0);
    disp("simulate pde, epsilon: " + num2str(epsilon) + ", front approaching stable stationary front to right" ) 
    IC= g(x0);
    u0 = IC(1,:);
    v0 = IC(2,:);
    T=T_values(i,3);
    simulate_pde_ex1f(u0,v0,x0,z0,T,epsilon)

     z0_values(i,:)=[a,b,5.5];
end
save( "z0_values.mat", "z0_values");
else
z0_values=load("z0_values.mat", "z0_values").z0_values;
T_values = [ 60 100 70; 60 100 70];
end

B=true;
if B
% simulate delay equation
disp("simulate delay differential equation using Monte Carlo integration")

disp("SIMULATION 1, front moving away from unstable SF to left.")
z0=posSF(1)-0.001;
 c0=0;
seed1= 97796;
delay_equation_linear_ex1f(z0,c0,seed1)

disp("SIMULATION 2, front moving away from unstable SF to right.")
z0= posSF(1)+0.001;
c0=0;
seed2=33218;
delay_equation_linear_ex1f(z0,c0,seed2)
    
disp("SIMULATION 3, front approaching stable SF from the right.")
z0= 5.5;
r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);
c0=r(4); % speed when far away from  support of f2 
seed3=87293;
delay_equation_linear_ex1f(z0,c0,seed3)
end

% visualize results
disp("visualize results")
%disp(z0_values);
visualize_data_ex1v3(posSF,z0_values,T_values)

% make video of travelling fronts interacting with stationary fronts 
make_video_ex1
