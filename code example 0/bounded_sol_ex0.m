%function used to define f_2 by tracing the shape of a more complicated
%function  |y|*sin(1+14*|y|^3).*exp(-1.2*|y|) by a spline polynomial
% the idea was to keep the features of the shape, but make it more
% efficient to compute with (by using the spline polynomial) 

% the function also computes the background state (v_b^-,q_b^-)(.;0) by 
% using the variation of constants formula. However, we will use a 
% different (numerically more precise) algorithm for computing the background states
% (see compute_bounded_solv3f.m) and only use bounded_sol_ex0.m for setting up f
function [pf,pq,pv]= bounded_sol_ex0

pf=f;
pq=qb;
pv=vb;

return
y= ppval(f,x);
%plot(x,y)
%axis([-10,10,-0.5,0.5])

[v,q]= compute_bounded_sol(x, @(x) ppval(f,x));
 figure()
 hold all
 plot(x,y)
 plot(x,v)
 plot(x,q)
 xlabel('$x$','Interpreter','latex')
 axis([-10,20,-0.3,0.3])


figure()
hold all
plot(v-1,q)


end

function [v,q]= compute_bounded_sol(x,f2)
h= x(2)-x(1);

N= length(x);
B1= zeros(N);
for i=1:N
B1(i,i:N)=f2(x(i:N)).*exp(x(i)-x(i:N));    
end
y1= sum(B1,2);

B2= zeros(N);
for i=2:N
B2(i,1:i-1)=f2(x(1:i-1)).*exp(-x(i-1)+x(1:i-1));    
end
y2= sum(B2,2);


v= -(y1+y2)/2;
v=h*v;

q= (-y1 + y2)/2;
q =h*q; 

end

function p = f
k = -3:3;
h=  k.*sin(1+14*k.^3).*exp(-1.2*abs(k));
a= -10:25;
b= [zeros(1,13),h,zeros(1,16)];
p= makima(a,b);
%f2 = @(x) ppval(p,x) ;
end

function p=qb
%a=-10:0.1:26;
a=-15:0.1:26;
[v,q]=compute_bounded_sol(a, @(x) ppval(f,x));
p =  spline(a,q);
%y=ppval(p,x)
end


function p=vb
%a=-10:0.1:26;
a=-15:0.1:26;
[v,q]=compute_bounded_sol(a, @(x) ppval(f,x));
p =  spline(a,v);
%y=ppval(p,x)
end
