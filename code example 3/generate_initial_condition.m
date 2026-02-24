function generate_initial_condition(epsilon)
%epsilon=0.1;
hat_tau = 1;
gamma=0.2;
alpha=2.5;


z0=0; % position of U_0
xl= -15;
xr=15;


x0 = linspace(xl,xr,200*(xr-xl));
% generates  front for delta2=0 with stable negative speed
g=const_coeff_front(alpha,gamma,hat_tau,epsilon,z0,x0);

IC= g(x0);
u0 = IC(1,:);
v0 = IC(2,:);
save( "ICfun" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + ".mat", "g");
save( "xinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat", "x0");
save( "uinit" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + ".mat", "u0");
save( "vinit" + "z0" + num2str(z0)+   "eps" +  num2str(epsilon) +  ".mat", "v0");

end