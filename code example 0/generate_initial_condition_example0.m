
function generate_initial_condition_example0(epsilon)
alpha= 0.5 ;
gamma= 0.2;
hat_tau=1;

z0=-2.5;

xl= -10;
xr=22;
S=20;

[g,x0]=const_coeff_front_ex0v2(alpha,gamma,hat_tau,epsilon,z0,S,xl,xr);

IC= g(x0);
u0 = IC(1,:);
v0 = IC(2,:);
save( "IC_funv2" + "z0" + num2str(z0)+  "eps" +  num2str(epsilon) + "S"+ num2str(S)+  ".mat", "g");
save( "x_initv2" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + "S"+ num2str(S)+  ".mat", "x0");
save( "u_initv2" + "z0" + num2str(z0) + "eps" +  num2str(epsilon) + "S"+ num2str(S)+ ".mat", "u0");
save( "v_initv2" + "z0" + num2str(z0)+   "eps" +  num2str(epsilon) + "S"+ num2str(S)+  ".mat", "v0");

end