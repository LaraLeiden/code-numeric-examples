% code for example 0 for article:
% Travelling front solutions in a spatially heterogeneous reaction-diffusion system
% https://arxiv.org/abs/2507.21797
% contact: l.a.van.vianen@gmail.com

% the numeric simulation is time intensive, especially for simulation of
% the PDE for the smallest values of epsilon

% the code is designed in a way to regularly save intermediate results, so
% that it is not needed to run the code from scratch if a runtime crash occurs

B=1; % set to 1 when running code for first time
if B
    epsilon_values=[0.2, 0.1, 0.05,  0.025 ];
    grid_interface_values=[ 400, 600, 600, 800 ]; % spatial discretization near interface

    for i=1:length(epsilon_values)
        epsilon=epsilon_values(i);
        grid_interface= grid_interface_values(i);

        % generate initial conditions and simulate pde
        disp("generate_initial_condition, epsilon: " +  num2str(epsilon))

        generate_initial_condition_example0(epsilon)
        disp("simulate pde, epsilon: "+ num2str(epsilon))

        simulate_pde_adaptivegrid_example0(epsilon,grid_interface)

    end
end

disp("compute q_b^-")
[pf,pq,pv]= bounded_sol_ex0;
f2=@(x) ppval(pf,x);

xl =-15;
xr= 25;
buffer=5;
xpos=0.005:0.005:(xr+buffer);
xneg=(xl-buffer):0.005:-0.005;
[x,v,q]= compute_bounded_solv3f(xpos,xneg,@(x) f2(x));
pq= makima(x,q);

B= 1; % set to 1 when running code for first time
if B
    % simulate delay equation
    disp("simulate delay equation using Monte Carlo integration")
    delay_equation_linear_ex0(f2,@(x) ppval(pq,x))

    disp("alternative simulation delay equation using implicit form")
    delay_equation_linear_ex0v3(f2,@(x) ppval(pq,x))
end


% visualize results
disp("visualize results")
visualize_data_ex0(f2,x,v,q)

