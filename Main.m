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

clear all
clc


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

f1 = figure();
t1 = tiledlayout(2,2);
title(t1,'Plots for t=0.25, t=0.5, t=0.75, t=1; For FTCS with initial condition u(x,t) = f(x)')

f2 = figure();
t2 = tiledlayout(2,2);
title(t2,'Plots for t=0.25, t=0.5, t=0.75, t=1; For FTCS with initial condition u(x,t) = g(x)')

for loop = 2:1:N
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = (-1*(c*deltaT/(2*deltax))*(statef(loop-1,xn+1)-statef(loop-1,xn-1)))+(statef(loop-1,xn));
        stateg(loop,xn) = (-1*(c*deltaT/(2*deltax))*(stateg(loop-1,xn+1)-stateg(loop-1,xn-1)))+(stateg(loop-1,xn));
    end
    
    nexttile(t1,1)
    plot(x,statef(76,:))
    nexttile(t1,2)
    plot(x,statef(151,:))
    nexttile(t1,3)
    plot(x,statef(226,:))
    nexttile(t1,4)
    plot(x,statef(301,:))

    nexttile(t2,1)
    plot(x,stateg(76,:))
    nexttile(t2,2)
    plot(x,stateg(151,:))
    nexttile(t2,3)
    plot(x,stateg(226,:))
    nexttile(t2,4)
    plot(x,stateg(301,:))
end
end

%FTCS(N,M,f,g,c,deltaT,deltax,x)

function LaxFriedrichs(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;

f3 = figure();
t3 = tiledlayout(2,2);
title(t3,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Lax-Friedrichs with initial condition u(x,t) = f(x)')

f4 = figure();
t4 = tiledlayout(2,2);
title(t4,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Lax-Friedrichs with initial condition u(x,t) = g(x)')

for loop = 2:1:N
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = 0.5*(1-Courant)*(statef(loop-1,xn+1)) + 0.5*(1+Courant)*(statef(loop-1,xn-1));
        stateg(loop,xn) = 0.5*(1-Courant)*(stateg(loop-1,xn+1)) + 0.5*(1+Courant)*(stateg(loop-1,xn-1));
    end
    
    nexttile(t3,1)
    plot(x,statef(76,:))
    nexttile(t3,2)
    plot(x,statef(151,:))
    nexttile(t3,3)
    plot(x,statef(226,:))
    nexttile(t3,4)
    plot(x,statef(301,:))

    nexttile(t4,1)
    plot(x,stateg(76,:))
    nexttile(t4,2)
    plot(x,stateg(151,:))
    nexttile(t4,3)
    plot(x,stateg(226,:))
    nexttile(t4,4)
    plot(x,stateg(301,:))


end

end

%LaxFriedrichs(N,M,f,g,c,deltaT,deltax,x)

function BasicUpwinding(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;

f5 = figure();
t5 = tiledlayout(2,2);
title(t5,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Basic Upwinding with initial condition u(x,t) = f(x)')

f6 = figure();
t6 = tiledlayout(2,2);
title(t6,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Basic Upwinding with initial condition u(x,t) = g(x)')

for loop = 2:1:N
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = (1-Courant)*(statef(loop-1,xn)) + (Courant)*(statef(loop-1,xn-1));
        stateg(loop,xn) = (1-Courant)*(stateg(loop-1,xn)) + (Courant)*(stateg(loop-1,xn-1));
    end

    nexttile(t5,1)
    plot(x,statef(76,:))
    nexttile(t5,2)
    plot(x,statef(151,:))
    nexttile(t5,3)
    plot(x,statef(226,:))
    nexttile(t5,4)
    plot(x,statef(301,:))

    nexttile(t6,1)
    plot(x,stateg(76,:))
    nexttile(t6,2)
    plot(x,stateg(151,:))
    nexttile(t6,3)
    plot(x,stateg(226,:))
    nexttile(t6,4)
    plot(x,stateg(301,:))

end

end

%BasicUpwinding(N,M,f,g,c,deltaT,deltax,x)


function LaxWendroff(N,M,f,g,c,deltaT,deltax,x)
statef = zeros(N,(2.*M)-1);
statef(1,:) = f;
stateg = zeros(N,(2.*M)-1);
stateg(1,:) = g;
Courant = c*deltaT/deltax;

f7 = figure();
t7 = tiledlayout(2,2);
title(t7,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Lax-Wendroff with initial condition u(x,t) = f(x)')

f8 = figure();
t8 = tiledlayout(2,2);
title(t8,'Plots for t=0.25, t=0.5, t=0.75, t=1; For Lax-Wendroff with initial condition u(x,t) = g(x)')

for loop = 2:1:N
    statef(loop,1) = 0;
    statef(loop,end) = 0;
    stateg(loop,1) = 0;
    stateg(loop,end) = 0;
    for xn = 2:1:(2.*M)-2
        statef(loop,xn) = statef(loop-1,xn) - 0.5*Courant*(statef(loop-1,xn+1)-statef(loop-1,xn-1)) + 0.5*Courant^2*(statef(loop-1,xn+1)-2*statef(loop-1,xn)+statef(loop-1,xn-1));
        stateg(loop,xn) = stateg(loop-1,xn) - 0.5*Courant*(stateg(loop-1,xn+1)-stateg(loop-1,xn-1)) + 0.5*Courant^2*(stateg(loop-1,xn+1)-2*stateg(loop-1,xn)+stateg(loop-1,xn-1));
    end
    
    nexttile(t7,1)
    plot(x,statef(76,:))
    nexttile(t7,2)
    plot(x,statef(151,:))
    nexttile(t7,3)
    plot(x,statef(226,:))
    nexttile(t7,4)
    plot(x,statef(301,:))

    nexttile(t8,1)
    plot(x,stateg(76,:))
    nexttile(t8,2)
    plot(x,stateg(151,:))
    nexttile(t8,3)
    plot(x,stateg(226,:))
    nexttile(t8,4)
    plot(x,stateg(301,:))

end

end


%LaxWendroff(N,M,f,g,c,deltaT,deltax,x)


function effectwithc(N,M,f,g,deltaT,deltax,x)

c = [0.5 0.75 1.25 2];
Courant = c.*deltaT./deltax;


for cour = Courant 
    statef2 = zeros(N,(2.*M)-1);
    statef2(1,:) = f;
    stateg2 = zeros(N,(2.*M)-1);
    stateg2(1,:) = g;

    statef3 = zeros(N,(2.*M)-1);
    statef3(1,:) = f;
    stateg3 = zeros(N,(2.*M)-1);
    stateg3(1,:) = g;

    statef4 = zeros(N,(2.*M)-1);
    statef4(1,:) = f;
    stateg4 = zeros(N,(2.*M)-1);
    stateg4(1,:) = g;
for loop = 2:1:N

    statef2(loop,1) = 0;
    statef2(loop,end) = 0;
    stateg2(loop,1) = 0;
    stateg2(loop,end) = 0;

    statef3(loop,1) = 0;
    statef3(loop,end) = 0;
    stateg3(loop,1) = 0;
    stateg3(loop,end) = 0;

    statef4(loop,1) = 0;
    statef4(loop,end) = 0;
    stateg4(loop,1) = 0;
    stateg4(loop,end) = 0;

    for xn = 2:1:(2.*M)-2

        statef2(loop,xn) = 0.5*(1-cour)*(statef2(loop-1,xn+1)) + 0.5*(1+cour)*(statef2(loop-1,xn-1));
        stateg2(loop,xn) = 0.5*(1-cour)*(stateg2(loop-1,xn+1)) + 0.5*(1+cour)*(stateg2(loop-1,xn-1));

        statef3(loop,xn) = (1-cour)*(statef3(loop-1,xn)) + (cour)*(statef3(loop-1,xn-1));
        stateg3(loop,xn) = (1-cour)*(stateg3(loop-1,xn)) + (cour)*(stateg3(loop-1,xn-1));

        statef4(loop,xn) = statef4(loop-1,xn) - 0.5*cour*(statef4(loop-1,xn+1)-statef4(loop-1,xn-1)) + 0.5*cour^2*(statef4(loop-1,xn+1)-2*statef4(loop-1,xn)+statef4(loop-1,xn-1));
        stateg4(loop,xn) = stateg4(loop-1,xn) - 0.5*cour*(stateg4(loop-1,xn+1)-stateg4(loop-1,xn-1)) + 0.5*cour^2*(stateg4(loop-1,xn+1)-2*stateg4(loop-1,xn)+stateg4(loop-1,xn-1));
    end

end
figure()
tile = tiledlayout(3,1);
nexttile(tile,1)
plot(x,statef2(301,:))
nexttile(tile,2)
plot(x,statef3(301,:))
nexttile(tile,3)
plot(x,statef4(301,:))

figure()
tile = tiledlayout(3,1);
nexttile(tile,1)
plot(x,stateg2(301,:))
nexttile(tile,2)
plot(x,stateg3(301,:))
nexttile(tile,3)
plot(x,stateg4(301,:))

end

end

%effectwithc(N,M,f,g,deltaT,deltax,x)

function effectwithdeltax(N,c,deltaT,xf)

Mlist = [101,501,1001];
deltaxlist = xf./(Mlist-1);


for deltax = deltaxlist 
    index = find(deltaxlist == deltax);
    M = Mlist(index);

    x = -xf:deltax:xf;
    f = exp(-1./max(1-x.^2,eps)).*(abs(x)<1);  %setting up f(x) initial condition
    g = x.*(x>0 & x<1);                        %setting up g(x) initial condition

    statef2 = zeros(N,(2.*M)-1);
    statef2(1,:) = f;
    stateg2 = zeros(N,(2.*M)-1);
    stateg2(1,:) = g;

    statef3 = zeros(N,(2.*M)-1);
    statef3(1,:) = f;
    stateg3 = zeros(N,(2.*M)-1);
    stateg3(1,:) = g;

    statef4 = zeros(N,(2.*M)-1);
    statef4(1,:) = f;
    stateg4 = zeros(N,(2.*M)-1);
    stateg4(1,:) = g;

    cour = c.*deltaT./deltax;
    for loop = 2:1:N

        statef2(loop,1) = 0;
        statef2(loop,end) = 0;
        stateg2(loop,1) = 0;
        stateg2(loop,end) = 0;

        statef3(loop,1) = 0;
        statef3(loop,end) = 0;
        stateg3(loop,1) = 0;
        stateg3(loop,end) = 0;

        statef4(loop,1) = 0;
        statef4(loop,end) = 0;
        stateg4(loop,1) = 0;
        stateg4(loop,end) = 0;

        for xn = 2:1:(2.*M)-2

            statef2(loop,xn) = 0.5*(1-cour)*(statef2(loop-1,xn+1)) + 0.5*(1+cour)*(statef2(loop-1,xn-1));
            stateg2(loop,xn) = 0.5*(1-cour)*(stateg2(loop-1,xn+1)) + 0.5*(1+cour)*(stateg2(loop-1,xn-1));

            statef3(loop,xn) = (1-cour)*(statef3(loop-1,xn)) + (cour)*(statef3(loop-1,xn-1));
            stateg3(loop,xn) = (1-cour)*(stateg3(loop-1,xn)) + (cour)*(stateg3(loop-1,xn-1));

            statef4(loop,xn) = statef4(loop-1,xn) - 0.5*cour*(statef4(loop-1,xn+1)-statef4(loop-1,xn-1)) + 0.5*cour^2*(statef4(loop-1,xn+1)-2*statef4(loop-1,xn)+statef4(loop-1,xn-1));
            stateg4(loop,xn) = stateg4(loop-1,xn) - 0.5*cour*(stateg4(loop-1,xn+1)-stateg4(loop-1,xn-1)) + 0.5*cour^2*(stateg4(loop-1,xn+1)-2*stateg4(loop-1,xn)+stateg4(loop-1,xn-1));
        end

    end
    figure()
    tile = tiledlayout(3,1);
    nexttile(tile,1)
    plot(x,statef2(end,:))
    nexttile(tile,2)
    plot(x,statef3(end,:))
    nexttile(tile,3)
    plot(x,statef4(end,:))

    figure()
    tile = tiledlayout(3,1);
    nexttile(tile,1)
    plot(x,stateg2(end,:))
    nexttile(tile,2)
    plot(x,stateg3(end,:))
    nexttile(tile,3)
    plot(x,stateg4(end,:))

end

end

%effectwithdeltax(N,c,deltaT,xf)


function effectwithdeltaT(M,f,g,c,x,deltax,tf)

Nlist = [101,501,1001];
deltaTlist = tf./(Nlist-1);


for deltaT = deltaTlist 
    index = find(deltaTlist == deltaT);
    N = Nlist(index);

    statef2 = zeros(N,(2.*M)-1);
    statef2(1,:) = f;
    stateg2 = zeros(N,(2.*M)-1);
    stateg2(1,:) = g;

    statef3 = zeros(N,(2.*M)-1);
    statef3(1,:) = f;
    stateg3 = zeros(N,(2.*M)-1);
    stateg3(1,:) = g;

    statef4 = zeros(N,(2.*M)-1);
    statef4(1,:) = f;
    stateg4 = zeros(N,(2.*M)-1);
    stateg4(1,:) = g;

    cour = c.*deltaT./deltax;
    for loop = 2:1:N

        statef2(loop,1) = 0;
        statef2(loop,end) = 0;
        stateg2(loop,1) = 0;
        stateg2(loop,end) = 0;

        statef3(loop,1) = 0;
        statef3(loop,end) = 0;
        stateg3(loop,1) = 0;
        stateg3(loop,end) = 0;

        statef4(loop,1) = 0;
        statef4(loop,end) = 0;
        stateg4(loop,1) = 0;
        stateg4(loop,end) = 0;

        for xn = 2:1:(2.*M)-2

            statef2(loop,xn) = 0.5*(1-cour)*(statef2(loop-1,xn+1)) + 0.5*(1+cour)*(statef2(loop-1,xn-1));
            stateg2(loop,xn) = 0.5*(1-cour)*(stateg2(loop-1,xn+1)) + 0.5*(1+cour)*(stateg2(loop-1,xn-1));

            statef3(loop,xn) = (1-cour)*(statef3(loop-1,xn)) + (cour)*(statef3(loop-1,xn-1));
            stateg3(loop,xn) = (1-cour)*(stateg3(loop-1,xn)) + (cour)*(stateg3(loop-1,xn-1));

            statef4(loop,xn) = statef4(loop-1,xn) - 0.5*cour*(statef4(loop-1,xn+1)-statef4(loop-1,xn-1)) + 0.5*cour^2*(statef4(loop-1,xn+1)-2*statef4(loop-1,xn)+statef4(loop-1,xn-1));
            stateg4(loop,xn) = stateg4(loop-1,xn) - 0.5*cour*(stateg4(loop-1,xn+1)-stateg4(loop-1,xn-1)) + 0.5*cour^2*(stateg4(loop-1,xn+1)-2*stateg4(loop-1,xn)+stateg4(loop-1,xn-1));
        end

    end
    figure()
    tile = tiledlayout(3,1);
    nexttile(tile,1)
    plot(x,statef2(end,:))
    nexttile(tile,2)
    plot(x,statef3(end,:))
    nexttile(tile,3)
    plot(x,statef4(end,:))

    figure()
    tile = tiledlayout(3,1);
    nexttile(tile,1)
    plot(x,stateg2(end,:))
    nexttile(tile,2)
    plot(x,stateg3(end,:))
    nexttile(tile,3)
    plot(x,stateg4(end,:))

end

end

%effectwithdeltaT(M,f,g,c,x,deltax,tf)