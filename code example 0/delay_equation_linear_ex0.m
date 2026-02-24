% numeric simulation of solution z(s) of delay differential equation.
% the numeric solution is piecewise linear (i.e. affine between subsequent
% grid points). 

% notes/suggestions for variations on numeric algorithm:
% - piecewise quadratic updates instead of piecewise linear
%   (does not seem to perform better than linear)
% - adjust number of Monte Carlo samples dynamically to reduce
% heteroskedasticy. (increase samples when noise increases)
% - use implicit form of delay differential equation

function delay_equation_linear_ex0(f2,q)

hat_tau = 1;
alpha=0.5;
gamma=0.2;

z0= -2.5;
r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);
c_limit=r(3); % speed when far away from  support of f2
% value of z' when delta_2=0. (or what z' tends to outside support of f)

tmin =0;
tmax= 25;
Rt=30; % temporal resolution (number of simulation steps per time unit)
N= Rt*tmax;
step = tmax/(N-1);
grid=linspace(tmin, tmax, N);
grid(4,1)=0; % adding 3 more rows to store z,z',a at each gridpoint
grid(3,1)= c_limit;  % we set z(0),z'(0)= (z_0,c_limit))
grid(2,1)=z0;


% random number generator settings
seed=9975;
rng(seed,"twister")


% number of samples for Monte Carlo

M=100000;

tic
for i=2: N

    % keep track of progress of simulation
    if mod(i,Rt)==0
        disp( num2str(i/Rt) + " : " + num2str(tmax))
    end

    % keep track of samples for w(0,s_i)
    W=0;

    amax= ceil(0.2/step); % change of c' over interval of length step is at most 2*a*step
    a= linspace(-amax,amax,101);

    s_i= grid(1,i);
    s_imin1= grid(1,i-1);
    z_imin1 =  grid(2,i-1);
    z_prime_imin1=grid(3,i-1);

    z_prime_i=z_prime_imin1+a;
    z_i = z_imin1+z_prime_i*(s_i-s_imin1);
  

    for m=1:M

        X = rand_exponential(1);
        R= rand_levy(0.5*X^2*hat_tau);

        number_of_steps= ceil(R/step);
        k = i - number_of_steps;

        if k<1

            z_prime_sminR=c_limit;
            z_sminR=  z0-c_limit*(R-s_i) ;


            D= (z_i-z_sminR)/R;

            % compute w(0,s_i)  given sampled X and R
            exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
            exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;

            w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2));

        elseif k<i-1

            s_k= grid(1,k);
            z_k = grid(2,k);
            z_prime_k=grid(3,k);
        
            z_sminR= z_k+z_prime_k*(s_i-R-s_k);
            z_prime_sminR=z_prime_k;


            D= (z_i-z_sminR)/R;

            % compute w(0,s_i)  given sampled X and R
            exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
            exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;

            w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2));

        else

   
            z_sminR= z_imin1+(z_prime_imin1+a)*(s_i-R-s_imin1);
            z_prime_sminR=z_prime_imin1 + a;

            D= (z_i-z_sminR)/R;

            % compute w(0,s_i)  given sampled X and R
            exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
            exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;

            w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2));

        end


        W=W+w;
     
    end

    w = W/M;
    error = alpha*hat_tau*w-alpha*q(z_i)+gamma - sqrt(2)/3*z_prime_i;
    F = griddedInterpolant(a,error);
    aopt= fzero( @(x) F(x), grid(4,i-1) );

    grid(4,i-1)= aopt;
    grid(2,i)= z_imin1+(z_prime_imin1+aopt)*(s_i-s_imin1);
    grid(3,i)=z_prime_imin1 + aopt;

end

time=toc;


save( "delaysol_lin" + "z0" + num2str(z0) +  "M" + num2str(M)+ "R" + num2str(Rt) + "tmax" + num2str(tmax)+ "seed"  + num2str(seed)+  ".mat", "grid" );

return
F=  figure();
hold all
plot(grid(1,:),grid(3,:))
plot( [0,tmax], [c_limit, c_limit],'k' )
axis([0,tmax,0.7,1.05])
xlabel("time $s$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )
saveas(F,[pwd + "/delayeqtimevelocity.fig" ],'fig')
saveas(F,[pwd + "/delayeqtimevelocity.jpg" ],'jpg')
saveas(F,[pwd + "/delayeqtimevelocity.pdf" ],'pdf')


F=  figure();
hold all
plot(grid(2,:),grid(3,:))
plot( [z0,20], [c_limit, c_limit],'k' )
axis([z0,20,0.7,1.05])

xlabel("position $z(s)$", "Interpreter", "latex" )
ylabel("velocity $z^\prime(s)$", "Interpreter", "latex" )
saveas(F,[pwd+ "/delayeqposvelocity.fig" ],'fig')
saveas(F,[pwd + "/delayeqposvelocity.jpg" ],'jpg')
saveas(F,[pwd + "/delayeqposvelocity.pdf" ],'pdf')

end


function y= rand_exponential(lambda)
y= -(1/lambda)*log(rand());
end

function y = rand_levy(rho)
y=rho/norminv(1-rand()/2)^2;
y = min(y,250);
end
