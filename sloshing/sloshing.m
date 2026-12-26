% SLOSHING  Lateral sloshing force in a cylindrical tank, equivalent pendulum model.
%
% Purpose: replace the liquid with n damped pendulums plus a fixed mass, choose n,
% and compute the force on the tank in several independent ways: built-in
% functions, analytical solution, numerical integration (ode) and Simulink.
%
% Input:   tank lateral acceleration u [m/s^2], applied as impulse or unit step.
%          Tank and liquid data are set in the local function "parameters".
% Output:  lateral force Fx [N], impulse, step and frequency responses, figures.
% State:   [theta_1; theta_1_dot; ...; theta_n; theta_n_dot] [rad, rad/s]
%
% Model:   step_response.slx (same folder as this script)
% Needs:   MATLAB R2024b or later (release of the models), Simulink, Control System Toolbox,
%          Signal Processing Toolbox

clear
clc
close all


%% Pendulum parameters
 t1.n=10;  % largest pendulum count of this first parameter set
 par = parameters(t1.n);


%% Impulse response, one pendulum: built-in function, analytical, modal and integrated
imp.n = 1;  % one pendulum is enough to compare the solution methods
% state-space matrices of the linearised pendulum model
[imp.A, imp.B, imp.C, imp.D] = pendulum_matrices(imp.n);
imp.sys = ss(imp.A, imp.B, imp.C, imp.D);
[imp.fun.y, imp.fun.t] = impulse(imp.sys,10);  % t [s], Fx [N] per unit impulse of acceleration

figure
subplot(2,2,1)
plot(imp.fun.t, imp.fun.y,'g', 'LineWidth', 1)
grid on
title('IMPULSE RESPONSE f-impulse')
xlabel('t [s]')
ylabel('Fx [N]')


% Analytical solution: y(t) = C*expm(A*t)*B (the direct term D is left out)

imp.an.t = linspace(0,10,10000);  % time grid [s]
imp.an.y = zeros(1,length(imp.an.t));

for ii = 1:length(imp.an.t)
    imp.an.y(ii) = imp.C*expm(imp.A*imp.an.t(ii))*imp.B;
end


subplot(2,2,2)
plot(imp.an.t, imp.an.y,'r', 'LineWidth', 1)
grid on
title('IMPULSE RESPONSE analytical')
xlabel('t [s]')
ylabel('Fx [N]')


% Modal form: same solution written in the eigenvector basis of A

[imp.V, imp.Lambda] = eig(imp.A);
imp.mod.t = imp.an.t;  % same time grid as the analytical solution, so the two can be compared
imp.mod.y = zeros(1,length(imp.mod.t));

for ii = 1:length(imp.mod.t)
    imp.mod.y(ii) = (imp.C*imp.V)*expm(imp.Lambda*imp.mod.t(ii))*(imp.V\imp.B);
end

subplot(2,2,3)
plot(imp.mod.t, real(imp.mod.y),'k', 'LineWidth', 1)  % complex-conjugate eigenvalues: the imaginary part is only round-off
grid on
title('IMPULSE RESPONSE modal form')
xlabel('t [s]')
ylabel('Fx [N]')


% Numerical integration: free response starting from the state set by the impulse

imp.Ode = ode;
imp.Ode.ODEFcn = @(t,x) imp.A*x;
imp.Ode.InitialTime = 0;
imp.Ode.InitialValue = [0;1*-1/par.l_v(1)];
imp.Ode.RelativeTolerance = 1e-3;
imp.Ode.Solver = "ode78";
imp.sol = solve(imp.Ode,0,10);
imp.int.t = imp.sol.Time;
imp.int.y = imp.C*imp.sol.Solution;

subplot(2,2,4)
plot(imp.int.t, imp.int.y ,'b', 'LineWidth', 1)
grid on
title('IMPULSE RESPONSE integration')
xlabel('t [s]')
ylabel('Fx [N]')


% zoom on one peak, where the four curves can be told apart
figure
grid on
plot(imp.an.t, imp.an.y,'r','LineWidth',2)
hold on
plot(imp.fun.t, imp.fun.y,'g', 'LineWidth',2)
hold on
plot(imp.mod.t, real(imp.mod.y),'k--', 'LineWidth', 2)
hold on
plot(imp.int.t, imp.int.y,'b', 'LineWidth',2)
xlabel('t [s]')
ylabel('Fx [N]')
xlim([0.73 0.83]);  % second peak [s]
hold off
title('IMPULSE RESPONSE: Methods Comparison')
legend('analytical','f-impulse','modal form','integration method','Location','southeast')
 clear ii

% Error of each method against the analytical solution [N] and its time step [s]
for ii = 1:length(imp.fun.t)
    imp.fun.err(ii) = (imp.C*expm(imp.A*imp.fun.t(ii))*imp.B-imp.fun.y(ii));
end
for ii = 1:length(imp.mod.t)
    imp.mod.err(ii) = (imp.C*expm(imp.A*imp.mod.t(ii))*imp.B-real(imp.mod.y(ii)));
end
for ii = 1:length(imp.int.t)
    imp.int.err(ii) = (imp.C*expm(imp.A*imp.int.t(ii))*imp.B-imp.int.y(ii));
end
% errors (top row) and step sizes (bottom row)
figure
%title('IMPULSE RESPONSE: Methods Comparison 2')
subplot(2,3,1)
grid on
plot(imp.fun.t,imp.fun.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('f-impulse','Location','southeast')
subplot(2,3,2)
grid on
plot(imp.mod.t,imp.mod.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('modal form','Location','southeast')
subplot(2,3,3)
grid on
plot(imp.int.t,imp.int.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('integration method','Location','southeast')
subplot(2,3,4)
grid on
plot(diff(imp.fun.t))
xlabel('node index')
ylabel('step size[s]')
legend('f-impulse','Location','southeast')
subplot(2,3,5)
grid on
plot(diff(imp.mod.t))
xlabel('node index')
ylabel('step size[s]')
legend('modal form','Location','southeast')
subplot(2,3,6)
grid on
plot(diff(imp.int.t))
xlabel('node index')
ylabel('step size[s]')
legend('integration method','Location','southeast')

% Solver choice: error and computation time of two solver/tolerance pairs

t3.Ode = ode;  % ode object passed to timed_solve
t3.Ode.ODEFcn = @(t,x) imp.A*x ;
t3.Ode.InitialValue = imp.B;


%timed_solve(odeobj,met,t0,tf,tolrel,tolabs,maxstep,time)
[t3.sol45,t3.t45] = timed_solve(t3.Ode, "ode45", 0, 10, 1e-4);
plot_solver_error(imp.A,imp.B,imp.C,imp.D,t3.sol45,"imp")
sgtitle('ODE45 + tol 1e-4')

[t3.sol78,t3.t78] = timed_solve(t3.Ode, "ode78", 0, 10, 1e-3);
plot_solver_error(imp.A,imp.B,imp.C,imp.D,t3.sol78,"imp")
sgtitle('ODE78 + tol 1e-3')

%% Convergence with the number of pendulums
% Each model is compared with the one that has one pendulum less, to pick the
% smallest n whose response no longer changes appreciably.

t4.nmax = 20;
t4.t_max = 100;  % simulated time [s]
t4.err.max_incr = zeros(1,t4.nmax-1);  % [%]
t4.err.quad_medio_incr = zeros(1,t4.nmax-1);  % [N^2]
par = parameters(t4.nmax);

for ii = 1:t4.nmax

    [t4.A{ii},t4.B{ii},t4.C{ii},t4.D{ii}] = pendulum_matrices(ii) ;
    t4.sys{ii} = ss(t4.A{ii},t4.B{ii},t4.C{ii},t4.D{ii});
    [t4.y{ii},t4.t{ii}] = impulse(t4.sys{ii},t4.t_max);

    if ii ~= 1
        t4.err.max_incr(ii-1) = max(abs(t4.y{ii}-t4.y{ii-1}))*100/max(abs(t4.y{ii-1}));
        t4.err.quad_medio_incr(ii-1) = (sum((t4.y{ii}-t4.y{ii-1}).^2))/length(t4.t{ii});
    end

end

% Power spectrum of the 20-pendulum impulse response over 100 s (sampled at 12 Hz):
% shows which pendulum frequencies carry the energy
tsampl = 0:1/12:100;
yy = zeros(1,length(tsampl));
for ii = 1:length(tsampl)
    yy(ii) = t4.C{20}*expm(t4.A{20}*tsampl(ii))*t4.B{20};
end
figure
pspectrum(yy,tsampl)
clearvars("tsampl","yy")

figure
grid on
plot(2:t4.nmax,t4.err.max_incr, 'LineWidth',2)
title('incremental maximum error')
xlabel('n')
ylabel('err%')

figure
plot(2:t4.nmax,t4.err.quad_medio_incr, 'LineWidth',2)
title('Incremental Mean Squared Error')
xlabel('n')
ylabel('err [N^2]')


clear ii

%% Step response, five pendulums: built-in function, analytical and integrated

Step.n = 5;  % number of pendulums chosen from the convergence study
Step.t_end = 100;  % [s]
[Step.A, Step.B, Step.C, Step.D] = pendulum_matrices(Step.n);  % matrices rebuilt for the chosen n


% Built-in step function

Step.sys = ss(Step.A, Step.B, Step.C, Step.D);
[Step.fun.y, Step.fun.t] = step(Step.sys,Step.t_end);

figure
subplot(3,1,1)
plot(Step.fun.t, Step.fun.y,'k')
grid on
title('STEP RESPONSE f-step')
xlabel('t[s]')
ylabel('Fx[N]')


% Analytical solution: C*A^-1*(expm(A*t) - I)*B + D

Step.an.t = 0:0.001:Step.t_end;
Step.an.y = zeros(1,length(Step.an.t));

for ii = 1:length(Step.an.t)
    Step.an.y(ii) = Step.C*inv(Step.A)*(expm(Step.A*Step.an.t(ii)) - ...
                          eye(length(Step.A)))*Step.B + Step.D*1;  % step amplitude 1 m/s^2
end

subplot(3,1,2)
plot(Step.an.t, Step.an.y,'r')
grid on
title('STEP RESPONSE analytical')
xlabel('t[s]')
ylabel('Fx[N]')


% Numerical integration from rest

Step.Ode = ode;
Step.Ode.ODEFcn = @(t,x) Step.A*x + Step.B*1;
Step.Ode.InitialTime = 0;
Step.Ode.InitialValue = zeros(length(Step.A),1);
Step.Ode.RelativeTolerance = 1e-3 ;
Step.Ode.Solver = "ode45";
Step.sol = solve(Step.Ode,0, Step.t_end);
Step.int.t = Step.sol.Time;
Step.int.y = Step.C*Step.sol.Solution + Step.D*ones(1,length(Step.sol.Solution));
subplot(3,1,3)
plot(Step.int.t, Step.int.y,'b')
grid on
title('STEP RESPONSE integration')
xlabel('t[s]')
ylabel('Fx[N]')


clear ii

% zoomed figure for comparison
figure
grid on
plot(Step.an.t, Step.an.y,'r','LineWidth',2)
hold on
plot(Step.fun.t, Step.fun.y,'k--', 'LineWidth', 2 )
hold on
plot(Step.int.t, Step.int.y,'b', 'LineWidth', 2)
xlabel('t [s]')
ylabel('Fx [N]')
xlim([1.03 1.07]);  % first positive peak [s]
hold off
title('STEP RESPONSE: Methods Comparison')
legend('analytical','f-step', 'integration method','Location','southwest')

% Error against the analytical solution [N] and time step [s]
for ii = 1:length(Step.fun.t)
    Step.fun.err(ii) = ((Step.C*inv(Step.A)*(expm(Step.A*Step.fun.t(ii)) - ...
                          eye(length(Step.A)))*Step.B + Step.D*1)-Step.fun.y(ii));
end
for ii = 1:length(Step.int.t)
    Step.int.err(ii) = ((Step.C*inv(Step.A)*(expm(Step.A*Step.int.t(ii)) - ...
                          eye(length(Step.A)))*Step.B + Step.D*1)-Step.int.y(ii));
end
% errors (top row) and step sizes (bottom row)
figure
%title('STEP RESPONSE: Methods Comparison 2')
subplot(2,2,1)
grid on
plot(Step.fun.t,Step.fun.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('f-step','Location','southeast')
subplot(2,2,2)
grid on
plot(Step.int.t,Step.int.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('integration method','Location','southeast')
subplot(2,2,3)
grid on
plot(diff(Step.fun.t))
xlabel('node index')
ylabel('step size[s]')
legend('f-step','Location','southeast')
subplot(2,2,4)
grid on
plot(diff(Step.int.t))
xlabel('node index')
ylabel('step size[s]')
legend('integration method','Location','southeast')

% Steady-state force [N] for a 1 m/s^2 step
Step.F= dcgain(Step.sys);


% Solver choice for the step response

t5.Ode = ode;
t5.Ode.ODEFcn = @(t,x) Step.A*x + Step.B*1 ;
t5.Ode.InitialValue = zeros(length(Step.A),1);


%timed_solve(odeobj,met,t0,tf,tolrel,tolabs,maxstep,time)
[t5.sol23,t5.t] = timed_solve(t5.Ode,"ode23",0,100, 1e-3);
plot_solver_error(Step.A,Step.B,Step.C,Step.D,t5.sol23,"step")
sgtitle('ODE23')

[t5.sol45,t5.t] = timed_solve(t5.Ode,"ode45",0,100, 1e-3);
plot_solver_error(Step.A,Step.B,Step.C,Step.D,t5.sol45,"step")
sgtitle('ODE45')

%% Frequency response from tank displacement to force, with and without sloshing

[t6.num, t6.den] = ss2tf(Step.A, Step.B, Step.C, Step.D);  % transfer function from acceleration [m/s^2] to force [N]
t6.H = tf(t6.num, t6.den);
s = tf('s');
t6.H = t6.H * s^2;  % times s^2: the input changes from acceleration to displacement [m]
figure
t6.k=bodeplot(t6.H);
setoptions(t6.k, 'FreqUnits', 'rad/s')
set(findall(t6.k, 'Type', 'line'), 'LineWidth', 2);

% frozen liquid: the whole mass moves rigidly with the tank, Fx = -m_liq*u
t6.fr.A = 0;
t6.fr.B = 0;
t6.fr.C = 0;
t6.fr.D = -par.m_liq ;
[t6.fr.num, t6.fr.den] = ss2tf(t6.fr.A, t6.fr.B, t6.fr.C, t6.fr.D);
t6.fr.H = tf(t6.fr.num, t6.fr.den);
s = tf('s');
t6.fr.H = t6.fr.H * s^2;

figure
t6.fr.k=bodeplot(t6.fr.H);
setoptions(t6.fr.k, 'FreqUnits', 'rad/s')
set(findall(t6.fr.k, 'Type', 'line'), 'LineWidth', 2);


%% Simulink model of the step response

t7.n=5;  % same number of pendulums as above
t7.par = parameters(t7.n);
t7.sim = sim('step_response.slx');
t7.time = t7.sim.tout;  % [s]
t7.u = t7.sim.u_sim;  % input acceleration [m/s^2]
t7.y = t7.sim.y_sim.Data;  % force on the tank [N]
figure
plot(t7.time,t7.y, 'LineWidth',2)
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
title('Simulink step response')
grid on


% Simulink against the analytical solution
figure ('Name','Comparison: Simulink and analytical solution', 'NumberTitle', 'off')
subplot(2,1,1)
plot(t7.time,t7.y,'r', 'LineWidth', 1.5)
title('Comparison Simulink and analytical solution')
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
grid on
hold on
plot(Step.an.t, Step.an.y,'k--', 'LineWidth',1.5)
legend(' simulink' ,'matlab', 'Location', 'southeast');
subplot(2,1,2)
plot(t7.time,t7.y,'r', 'LineWidth', 1.5)
title('Zoomed Comparison: Simulink and analytical solution')
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
grid on
hold on
plot(Step.an.t, Step.an.y,'k--', 'LineWidth',1.5)
legend(' simulink' ,'matlab', 'Location', 'southeast');
xlim([0.9 1.17]);

% Simulink against each of the previous solutions
figure
subplot(1,3,1)
plot(t7.time,t7.y,'r', 'LineWidth', 1.5)
title('Zoomed Comparison Simulink and Matlab step function')
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
grid on
hold on
plot(Step.fun.t, Step.fun.y,'k--', 'LineWidth',1.5)
legend(' simulink' ,'matlab step', 'Location', 'southeast')
xlim([0.9 1.17]);

subplot(1,3,2)
plot(t7.time,t7.y,'r', 'LineWidth', 1.5)
title('Zoomed Comparison Simulink and analytical solution')
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
grid on
hold on
plot(Step.an.t, Step.an.y,'g--', 'LineWidth',1.5)
legend(' simulink' ,'analytical', 'Location', 'southeast')
xlim([0.9 1.17]);

subplot(1,3,3)
plot(t7.time,t7.y,'r', 'LineWidth', 1.5)
title('Zoomed Comparison Simulink and numerical integration')
xlabel('t [s]')
ylabel('F_x [N]','Interpreter', 'tex' )
grid on
hold on
plot(Step.int.t, Step.int.y,'b--', 'LineWidth',1.5)
legend(' simulink' ,'numerical integration', 'Location', 'southeast')
xlim([0.9 1.17]);

% Error against the analytical solution [N] and time step [s]
for ii = 1:length(t7.time)
    t7.err(ii) = ((Step.C*inv(Step.A)*(expm(Step.A*t7.time(ii)) - ...
                          eye(length(Step.A)))*Step.B + Step.D*1)-t7.y(ii));
end
% errors (top row) and step sizes (bottom row)
figure
subplot(2,3,2)
grid on
plot(Step.fun.t,Step.fun.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('f-step','Location','southeast')
subplot(2,3,1)
grid on
plot(t7.time,t7.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('simulink','Location','southeast')
subplot(2,3,3)
grid on
plot(Step.int.t,Step.int.err)
xlabel('t [s]')
ylabel('err compared to analytical [N]')
legend('integration method','Location','southeast')
subplot(2,3,5)
grid on
plot(diff(Step.fun.t))
xlabel('node index')
ylabel('step size[s]')
legend('f-step','Location','southeast')
subplot(2,3,4)
grid on
plot(diff(t7.time))
xlabel('node index')
ylabel('step size[s]')
legend('simulink','Location','southeast')
subplot(2,3,6)
grid on
plot(diff(Step.int.t))
xlabel('node index')
ylabel('step size[s]')
legend('integration method','Location','southeast')


%% Local functions


function par = parameters(n)
    % parameters
    % Equivalent mechanical model of the liquid in an upright cylindrical tank,
    % with the formulas of Dodge (2000).
    %
    % INPUT
    %   n     number of pendulums (scalar)
    %
    % OUTPUT
    %   par   struct: m_liq total liquid mass [kg], m0 fixed mass [kg],
    %         m_v pendulum masses [kg], l_v pendulum lengths [m],
    %         w_v natural frequencies [rad/s], f_v natural frequencies [Hz],
    %         c_v rotational damping coefficients [N m s/rad], g [m/s^2]

    rho = 1000;  % liquid density [kg/m^3] (water)
    d = 1;  % tank diameter [m]
    h = 1;  % liquid height [m]
    g = 9.81;  % [m/s^2]
    smorz = 0.003*ones(1,n);  % damping ratio of each sloshing mode [-]
    par.m_liq = (pi/4)*rho*d^2*h;  % total liquid mass [kg]

    csi_v = zeros(1,n);  % mode constants of the cylindrical tank [-]; beyond the third they are spaced by pi
    par.m_v = zeros(1,n);  % pendulum masses [kg]
    par.l_v = zeros(1,n);  % pendulum lengths [m]
    par.w_v = zeros(1,n);  % natural frequencies [rad/s]

    switch n
        case 1
            csi_v(1) = 1.841;
        case 2
            csi_v(1:2) = [1.841 5.329];
        case 3
            csi_v(1:3) = [1.841 5.329 8.531];
        otherwise
            csi_v(1:3) = [1.841 5.329 8.531];
            csi_v(4:n) = csi_v(3) + pi*(1:n-3);
    end

    par.m_v = par.m_liq * ( ( d* tanh(2*csi_v*h/d) ) ./ ( csi_v .* (csi_v.^2 - 1) * h) );
    par.l_v = d ./ ( 2 * csi_v .* tanh(2*csi_v*h / d));
    par.w_v = sqrt(g ./ par.l_v);

    par.m0 = par.m_liq - sum(par.m_v);
    par.f_v = par.w_v /(2*pi);  % [Hz]

    par.c_v = 2*par.m_v.*par.w_v.*par.l_v.^2 .*smorz;  % from the damping ratio, c = 2*zeta*m*w*l^2
    par.g=g;

end


function [A,B,C,D] = pendulum_matrices(n)
    % pendulum_matrices
    % State-space matrices of the linearised model with n pendulums.
    %
    % INPUT
    %   n     number of pendulums (scalar)
    %
    % OUTPUT
    %   A     2n x 2n, B 2n x 1, C 1 x 2n, D 1x1
    %         input: tank acceleration [m/s^2], output: force on the tank [N]

    g = 9.81;  % [m/s^2]
    par = parameters(n) ;
    A = zeros(n*2);
    B = zeros(n*2,1);
    C = zeros(1,n*2);
    D = zeros(1,1);

    for ii = 1:n
        A(ii*2-1,ii*2) = 1;
        A(ii*2,ii*2-1) = -g/par.l_v(ii);
        A(ii*2,ii*2) = -par.c_v(ii)/(par.m_v(ii)*(par.l_v(ii)^2));
        B(ii*2) = -1/par.l_v(ii);
        C(ii*2-1) = par.m_v(ii)*g;
        C(ii*2) = par.c_v(ii)/par.l_v(ii);
    end

    D = -par.m0;

end


function [sol,t] = timed_solve(odeobj,met,t0,tf,tolrel,tolabs,maxstep,time)
  % timed_solve
  % Integrates an ode object with the chosen solver and times the solution.
  %
  % INPUT
  %   odeobj    ode object with ODEFcn and InitialValue already set
  %   met       solver name, e.g. "ode45"
  %   t0, tf    initial and final time [s]
  %   tolrel    relative tolerance (optional)
  %   tolabs    absolute tolerance (optional)
  %   maxstep   maximum step size [s] (optional)
  %   time      time points where the solution is wanted [s] (optional)
  %
  % OUTPUT
  %   sol       solution returned by solve
  %   t         computation time [s]

    % define like this before the function call
    % obj = ode;
    % obj.ODEFcn = @(t,x) A*x ;
    % obj.InitialValue = B;

    odeobj.Solver = met;
    odeobj.InitialTime = t0;

    % only the first four inputs are mandatory
    if nargin > 4
        odeobj.RelativeTolerance = tolrel;
    end
    if nargin > 5
        odeobj.AbsoluteTolerance = tolabs;
    end
    if nargin > 6
        odeobj.SolverOptions.MaxStep = maxstep;
    end

    if nargin == 8
        tic
        sol = solve(odeobj,time);
        t = toc;
    else
        tic
        sol = solve(odeobj,t0,tf);
        t = toc;
    end

end


function plot_solver_error(A,B,C,D,sol,u)

% plot_solver_error
    % Plots a numerical solution against the analytical one: output, output error,
    % state errors and step size.
    %
    % INPUT
    %   A, B, C, D   state-space matrices
    %   sol          solution returned by solve
    %   u            input type, "imp" (impulse) or "step"

    h = diff(sol.Time);
    errx = zeros(length(A),length(sol.Time));
    erry = zeros(1,length(sol.Time));

    % absolute error of every state and of the output at the solver time points
    for ii = 1:length(A)
        vec = zeros(1,length(A));
        vec(ii) = 1;
        for jj = 1:length(sol.Time)
            if isequal(u,"imp")
                errx(ii,jj) = abs(sol.Solution(ii,jj)-vec*expm(A*sol.Time(jj))*B);
                if ii == length(A)
                    erry(jj) =  abs(C*sol.Solution(:,jj) - C*expm(A*sol.Time(jj))*B);
                end
            elseif isequal(u,"step")
                errx(ii,jj) = abs(sol.Solution(ii,jj)-vec*inv(A)*(expm(A*sol.Time(jj)) - eye(length(A)))*B);
                if ii == length(A)
                    erry(jj) =  abs(C*sol.Solution(:,jj) - C*inv(A)*(expm(A*sol.Time(jj)) - eye(length(A)))*B);
                end
            end

        end
    end

    % analytical output on a finer grid, for plotting
    t = sol.Time(1):0.01:sol.Time(end);
    yanal = zeros(1,length(t));
    for ii = 1:length(t)
        if isequal(u,"imp")
             yanal(ii) = C*expm(A*t(ii))*B;
        elseif isequal(u,"step")
            yanal(ii) = C*inv(A)*(expm(A*t(ii)) - eye(length(A)))*B + D*1;
        end
    end
    if isequal(u,"imp")
        y = C*sol.Solution;
    elseif isequal(u,"step")
        y = C*sol.Solution + D*ones(1,length(sol.Solution));
    end


    figure
    subplot(2,2,1)
    plot(t,yanal)
    title('analytical vs integration')
    hold on
    plot(sol.Time,y,'Marker','o','MarkerSize',2)
    hold off

    subplot(2,2,2)
    plot(sol.Time,erry)
    title('err\_y')

    subplot(2,2,3)
    plot(sol.Time,errx)
    title('err\_states')

    subplot(2,2,4)
    plot(h)
    title('step size h')


end
