%To do:
% Consider equation du/dt + c*du/dx = 0 (2)
% Solve with initial conditions u(x,t) = f(x) and = g(x) for x = 0 and t = 0
% f(x) = e^ (-1/1-x^2) if mod(x) < 1 else 0
% g(x) = x if 0<x<1 else 0
% Use FTCS plot solution as function of x in uniform intervals of t 
% Is this numerically stable or unstable, can it be made less unstable by reducing time step delta t for a fixed C
% Use Lax-Friedrichs again plot as function of x in uniform intervals of t 
% What happens to performance for different values of C and for different values of delta t at fixed C, Perform stability analysis, for what values of C is it stable.
% Compare FTCS and Lax-Friedrichs, which is better or are they both good/ neither of them are
% Use basic upwinding method, compare to Lax-Friedrichs method. According to stability analysis what are constraints on C
% Use Lax-Wendroff method, compare to Lax-Friedrichs method. According to stability analysis what are constraints on C
% f(x) and g(x) behave differently, what are general limitations and strengths of methods tested
% What method is the best, reasons for different behaviour, expected to hold for more complicated PDE's
% Pick a feature of problems investigated and think of how it can lead to different approach if it were changed or generalised.


