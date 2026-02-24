% code for example 2 for article:
% Travelling front solutions in a spatially heterogeneous reaction-diffusion system
% https://arxiv.org/abs/2507.21797
% contact: l.a.van.vianen@gmail.com

% the code is designed in a way to regularly save intermediate results, so
% that it is not needed to run the code from scratch if a runtime crash occurs

epsilon=0.1;

%c0_values=[-0.310,-0.309 ]
c0_values=[-0.311,-0.3079];

T_values=[5.2,5.2];

b=1;
if b
for i=1:length(c0_values) 

c0= c0_values(i);
T= T_values(i);
 disp("generate initial condition, front connecting velocities c_0<0 to c_p>0")
 direction_reversing_front3(epsilon,c0)

disp("simulate PDE, front connecting velocities c_0<0 to c_p>0 ")
simulate_pde_adaptivegrid_ex2v3(epsilon,c0,T)

end
end

b=1;
if b
    % simulate delay differential equation
disp("simulate delay differential equation using Monte Carlo integration")
disp("front connecting velocities c_0<0 to c_m<0 ")
seed=93177387; %moves to negative stable speed 
delay_equation_linear_ex2(seed)

seed=95487421; % moves to positive stable speed 
disp("front connecting velocities c_0<0 to c_p>0 ")
delay_equation_linear_ex2(seed)
end

visualize_data_ex2bf(c0_values,T_values)