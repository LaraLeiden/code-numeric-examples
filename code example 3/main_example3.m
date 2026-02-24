% code for example 3 for article:
% Travelling front solutions in a spatially heterogeneous reaction-diffusion system
% https://arxiv.org/abs/2507.21797
% contact: l.a.van.vianen@gmail.com

% the code is designed in a way to regularly save intermediate results, so
% that it is not needed to run the code from scratch if a runtime crash occurs

epsilon_values= [0.1 0.05 ];
time = zeros([length(epsilon_values),2]);

for i=1:length(epsilon_values)
    epsilon= epsilon_values(i);
 
    tic;
     disp("generate initial condition, epsilon: " + num2str(epsilon))
     generate_initial_condition(epsilon)
    time(i,1)=toc;

    tic; 
    disp("simulate PDE, epsilon: " + num2str(epsilon))
    simulate_pde_adaptivegrid_ex3(epsilon)
    time(i,2)=toc;
end

 % simulate delay equation
 disp("simulate delay differential equation using Monte Carlo integration")
 
 tic;
 delay_equation_linear
 time2=toc;
visualize_data_ex3v2

disp(time)
disp(time2)