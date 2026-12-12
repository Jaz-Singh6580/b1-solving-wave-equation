%To do:
% Consider equation du/dt + c*du/dx = 0 (2)
% Solve with initial conditions u(x,t) = f(x) and = g(x) for x = 0 and t = 0
% f(x) = e^ (-1/1-x^2) if mod(x) < 1 else 0 (Done)
% g(x) = x if 0<x<1 else 0   (Done)
% Use FTCS plot solution as function of x in uniform intervals of t (Done)
% Is this numerically stable or unstable, can it be made less unstable by reducing time step delta t for a fixed C
% Use Lax-Friedrichs again plot as function of x in uniform intervals of t (Done)
% What happens to performance for different values of C and for different values of delta t at fixed C, Perform stability analysis, for what values of C is it stable.
% Compare FTCS and Lax-Friedrichs, which is better or are they both good/ neither of them are
% Use basic upwinding method, compare to Lax-Friedrichs method. According to stability analysis what are constraints on C
% Use Lax-Wendroff method, compare to Lax-Friedrichs method. According to stability analysis what are constraints on C
% f(x) and g(x) behave differently, what are general limitations and strengths of methods tested
% What method is the best, reasons for different behaviour, expected to hold for more complicated PDE's
% Pick a feature of problems investigated and think of how it can lead to different approach if it were changed or generalised.

tf = 1;
xf = 3;
N = 301;
M = 301;
c = 1;
deltaT = tf/(N-1);
deltax = xf/(M-1);
n = 0:1:N-1;
l = -(M-1):1:M-1;
x = -xf:deltax:xf;
t = 0:deltaT:tf;
f = exp(-1./max(1-x.^2,eps)).*(abs(x)<1);  %setting up f(x) initial condition
g = x.*(x>0 & x<1);                        %setting up g(x) initial condition

%FTCS
function FTCS(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
%figure
%plot(x,stateg(1,:))
for loop = 2:1:N-1
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = (-1*(c*deltaT/(2*deltax))*(statef(loop-1,xn+1)-statef(loop-1,xn-1)))+(statef(loop-1,xn));
        stateg(loop,xn) = (-1*(c*deltaT/(2*deltax))*(stateg(loop-1,xn+1)-stateg(loop-1,xn-1)))+(stateg(loop-1,xn));
    end
    %close
    plot(x,stateg(loop,:))
    pause(0.1)
end
end

%FTCS(N,M,f,g,c,deltaT,deltax,x)

function LaxFriedrichs(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;
for loop = 2:1:N-1
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = 0.5*(1-Courant)*(statef(loop-1,xn+1)) + 0.5*(1+Courant)*(statef(loop-1,xn-1));
        stateg(loop,xn) = 0.5*(1-Courant)*(stateg(loop-1,xn+1)) + 0.5*(1+Courant)*(stateg(loop-1,xn-1));
    end
    %close
    plot(x,statef(loop,:))
    pause(0.1)
end

end

%LaxFriedrichs(N,M,f,g,c,deltaT,deltax,x)

function BasicUpwinding(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;
for loop = 2:1:N-1
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = (1-Courant)*(statef(loop-1,xn)) + (Courant)*(statef(loop-1,xn-1));
        stateg(loop,xn) = (1-Courant)*(stateg(loop-1,xn)) + (Courant)*(stateg(loop-1,xn-1));
    end
    %close
    plot(x,statef(loop,:))
    pause(0.1)
end

end

%BasicUpwinding(N,M,f,g,c,deltaT,deltax,x)


function LaxWendoff(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;
for loop = 2:1:N-1
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = statef(loop-1,xn) - 0.5*Courant*(statef(loop-1,xn+1)-statef(loop-1,xn-1)) + 0.5*Courant^2*(statef(loop-1,xn+1)-2*statef(loop-1,xn)+statef(loop-1,xn-1));
        stateg(loop,xn) = stateg(loop-1,xn) - 0.5*Courant*(stateg(loop-1,xn+1)-stateg(loop-1,xn-1)) + 0.5*Courant^2*(stateg(loop-1,xn+1)-2*stateg(loop-1,xn)+stateg(loop-1,xn-1));
    end
    %close
    plot(x,statef(loop,:))
    pause(0.1)
end

end


LaxWendoff(N,M,f,g,c,deltaT,deltax,x)