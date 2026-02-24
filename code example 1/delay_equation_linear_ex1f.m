% numeric simulation of solution z(s) of delay differential equation.
% the numeric solution is piecewise linear (i.e. affine between subsequent
% grid points). 

% notes/suggestions for variations on numeric algorithm:
% - piecewise quadratic updates instead of piecewise linear
%   (does not seem to perform better than linear)
% - adjust number of Monte Carlo samples dynamically to reduce
% heteroskedasticy. (increase samples when noise increases)
% partial implementation with sample numbers M1, M2 given
% - use implicit form of delay differential equation

function delay_equation_linear_ex1f(z0,c0,seed) 

f2=@(x) 0.3*exp(-0.5*(x+0.1).^2)+0.33*exp(- 2*(x+1.5).^2)-0.53*exp( -2*(x+0.75).^2 ) + ...
     + 0.25*exp( -4*(x-0.1).^2  ) - 0.4*exp(-3*(x-1).^2);

hat_tau = 1;
gamma=-0.2;
alpha = -2;

xr=15;
x= load( "xb" + "xr" + num2str(xr) + ".mat", "x").x;
pq=load( "qb" + "xr" + num2str(xr) + ".mat", "q").q;
ppq= makima(x,pq);
q= @(x) ppval(ppq,x);


%q=load( "qb" + "xr" + num2str(xr) + ".mat", "q").q;

r=roots( [2/9*hat_tau^2, -hat_tau^2*2*sqrt(2)/3*gamma, 8/9+hat_tau^2*(gamma^2-alpha^2), -8*gamma*sqrt(2)/3, 4*gamma^2  ]);

tmin =0;
tmax= 80;  
Rt=30; % temporal resolution (number of simulation steps per time unit) 
N= Rt*tmax;
step = tmax/(N-1);
grid=linspace(tmin, tmax, N);
grid(4,1)=0; % adding 3 more rows to store z,z',a at each gridpoint
grid(3,1)= c0;  % we set z(0),z'(0)= (z_0,c0))
grid(2,1)=z0;

rng(seed,"twister")

% number of samples for Monte Carlo
% M2 can be chosen larger than M1 to increase number of Monte Carlo samples if variance
% increases
M1=100000;
M2=100000;
counter=0;

   tic
for i=2: N

    % keep track of progress of simulation
    if mod(i,Rt)==0
       
    disp(num2str(i/Rt) +" : " + num2str(tmax))
    end


    % keep track of samples for w(0,s_i)
    W=0; 
    

    amax= ceil(0.2/step); % change of c' over interval of length step is at most 2*a*step
    a= linspace(-amax,amax,101);

    s_i= grid(1,i); 
    s_imin1= grid(1,i-1);
    z_imin1 =  grid(2,i-1); 
    z_prime_imin1=grid(3,i-1);
           

    %z_i= z_imin1+z_prime_imin1*(s_i-s_imin1)+a*(s_i-s_imin1).^2;
    z_prime_i=z_prime_imin1+a;
    z_i = z_imin1+z_prime_imin1*(s_i-s_imin1);
   
    %z_prime_i=z_prime_imin1 + 2*a*(s_i-s_imin1);
         
   
   
   M= M1;
   
   b= floor(0.1*Rt);

   if b<i
   if abs(z_prime_imin1  - grid(3,i-b) )> 1.5
%     l=  z_prime_imin1  - grid(3,i-b);
   counter =1    ;
   end 

   end

   if counter>0 
   M=M2;
   counter = counter +1;
   end 


   if counter > 2*Rt 
       counter
   counter =0;
   end

    for m=1:M
       

        X = rand_exponential(1);
        R= rand_levy(0.5*X^2*hat_tau);

        number_of_steps= ceil(R/step);
        k = i - number_of_steps; 
        
        if k<1

        z_prime_sminR=c0;
        z_sminR=  z0-c0*(R-s_i) ;


        D= (z_i-z_sminR)/R;

     % compute w(0,s_i)  given sampled X and R
       exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
       exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;
       
       w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2)); 


        elseif k<i-1    

        s_k= grid(1,k);        
        z_k = grid(2,k); 
        z_prime_k=grid(3,k);
        %a_k= grid(4,k);
    
  %      z_sminR= z_k+z_prime_k*(s_i-R-s_k)+a_k*(s_i-R-s_k)^2;
  %      z_prime_sminR=z_prime_k + 2*a_k*(s_i-R-s_k);
        z_sminR= z_k+z_prime_k*(s_i-R-s_k);
        z_prime_sminR=z_prime_k; 
      

        D= (z_i-z_sminR)/R;

     % compute w(0,s_i)  given sampled X and R
       exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
       exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;
       
       w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2)); 
        
        else
            
        s_k= grid(1,k);        
        z_k = grid(2,k); 
        z_prime_k=grid(3,k);
         
        %z_sminR= z_imin1+z_prime_imin1*(s_i-R-s_imin1)+a*(s_i-R-s_imin1)^2;
        %z_prime_sminR=z_prime_imin1 + 2*a*(s_i-R-s_imin1);
        
        z_sminR= z_imin1+(z_prime_imin1+a)*(s_i-R-s_imin1);
        z_prime_sminR=z_prime_imin1 + a;


        D= (z_i-z_sminR)/R;

     % compute w(0,s_i)  given sampled X and R
       exponent_1=-(1/hat_tau+ (hat_tau/4)*D.^2)*R+ (1/2)*hat_tau*D*X;
       exponent_2=-(1/hat_tau+ (hat_tau/4)*D.^2)*R-(1/2)*hat_tau*D*X;
       
       w= (1/hat_tau)*R/X*z_prime_sminR.*(1+f2(z_sminR)).*(exp(exponent_1)+ exp(exponent_2)); 
        
        end 
       

       W=W+w;
     % update griddata 
    end
      
   w = W/M;
   error = alpha*hat_tau*w-alpha*q(z_i)+gamma - sqrt(2)/3*z_prime_i;
   


   F = griddedInterpolant(a,error);
   
%   figure()
%   hold all
%   plot(a,w)


  % minimize error over a

   aopt= fzero( @(x) F(x), grid(4,i-1) );

   %if mod(i,20)==0
   % b=   -alpha*q(c_imin1)+gamma
   % plot(a,error)
    %pause(0.1)
    %hold on
    %end


%  [m,I]= min(abs(error));
 

  % set a equal to value achieving minimum

%  grid(4,i-1)= a(I);
%  grid(2,i)=c_i(I);
 % grid(3,i)=c_prime_i(I);

%grid(5,i-1)= F(aopt);
%  grid(4,i-1)= aopt;
 % grid(2,i)= z_imin1+z_prime_imin1*(s_i-s_imin1)+aopt*(s_i-s_imin1).^2;
  %grid(3,i)=z_prime_imin1 + 2*aopt*(s_i-s_imin1);
  grid(4,i-1)= aopt;
  grid(2,i)= z_imin1+(z_prime_imin1+aopt)*(s_i-s_imin1);
  grid(3,i)=z_prime_imin1 + aopt;

end

time=toc

z0str= num2str(z0);
z0str(2)='d';  % replace '.' by 'd' 
directionstr='';

if grid(2,end)> z0
directionstr='right'; 
else
directionstr='left'; 
end

M=M1;
save( "delaysol_lin" + "z0"+ num2str(z0) +  "M" + num2str(M)+ "R" + num2str(Rt) + "tmax" + num2str(tmax)  +"seed"+ num2str(seed)+ directionstr + ".mat", "grid" );

return
 figure()
 hold all
 plot(grid(2,:),grid(1,:))

  figure()
 hold all
 plot(grid(1,:),grid(3,:))
 plot( [0,tmax], [r(4), r(4)],'k' )
axis([0,tmax,-0.4,0.1])

   figure()
 hold all
 plot(grid(2,:),grid(3,:))
plot( [-11,11], [r(4), r(4)],'k' )
axis([-4,4,-0.4,0.1])

end

       

function y= rand_exponential(lambda)
y= -(1/lambda)*log(rand());
end

function y = rand_levy(rho)
y=rho/norminv(1-rand()/2)^2;
y = min(y,15);
end
