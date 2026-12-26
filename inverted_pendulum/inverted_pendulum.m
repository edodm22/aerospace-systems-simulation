% INVERTED_PENDULUM  Dynamics and control of a pendulum on a cart.
%
% Purpose: simulate the nonlinear system, compare it with its linearisation and
% control the upright pendulum: P control, PD that stabilises the angle, and
% full-state feedback that also regulates the cart. Uses ode objects, transfer functions and Simulink.
%
% Input:   horizontal force F on the cart [N]. Data are set in the first section.
% Output:  time and frequency responses, controller gains, figures, animation.
% State:   [x; x_dot; theta; theta_dot] [m, m/s, rad, rad/s]
%          theta = 0 upright, theta = pi hanging down
%
% Models:  open_loop_integrators.slx, open_loop_matlab_function.slx,
%          open_loop_linear.slx, closed_loop_pd.slx (same folder as this script)
% Needs:   MATLAB R2024b or later (release of the models), Simulink, Control System Toolbox

clear
clc
close all


%% Nonlinear response, pendulum hanging: force of 1, 5 and 25 N from t = 1 s to 2 s

m=0.1;  % point mass at the pendulum tip [kg]
c=0.1;  % viscous friction coefficient along the guide [N s/m]
M=3;  % cart mass [kg]
g=9.8;  % [m/s^2]
l=0.75;  % pendulum length [m]
b=0.001;  % viscous friction coefficient at the pivot [N m s/rad]

x0=[0;0;pi;0];  % at rest with the pendulum hanging down

% force = 1N
t1.nl1.step.t_end = 20;
t1.nl1.step.tv = 0:0.001:t1.nl1.step.t_end;
f1=@(t) 0*(t<1) + 1*(t>=1) + -1*(t>=2);  % 1 s force pulse [N]
figure ('Name','Case F=1 N', 'NumberTitle', 'off')
subplot(1,3,1)
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv), 'LineWidth', 1)
title('Input force (F=1N)')
xlabel('t (s)')
ylabel('Force (N)')

% x = [x ; x_dot; theta; theta_dot]   state vector
x_dot = @(t,x)...
    [
        x(2);

        -m*l*cos(x(3))/(M+m)*(((-m/(M+m))*sin(x(3))*cos(x(3))*x(4)^2 +...
        c/((M+m)*l)*cos(x(3))*x(2) - f1(t)/((M+m)*l)*cos(x(3)) - ...
        b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1- m/(M+m)*cos(x(3))^2)) + ...
        m*l*sin(x(3))/(M+m)*x(4)^2 - c/(M+m)*x(2) + f1(t)/(M+m);

        x(4);

        (-m/(M+m)*sin(x(3))*cos(x(3))*x(4)^2 + c/((M+m)*l)*cos(x(3))*x(2) - ...
        f1(t)/((M+m)*l)*cos(x(3)) - b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1 -...
        m/(M+m)*cos(x(3))^2);
    ];

t1.nl1.t_end = 20;
t1.nl1.Ode = ode;
t1.nl1.Ode.ODEFcn = @(t,x) x_dot(t,x);
t1.nl1.Ode.InitialTime = 0;
t1.nl1.Ode.InitialValue = x0;
t1.nl1.Ode.RelativeTolerance = 1e-5 ;
t1.nl1.Ode.Solver = "ode78";
t1.nl1.sol = solve(t1.nl1.Ode, 0,t1.nl1.t_end);
t1.nl1.t = t1.nl1.sol.Time;  % [s]
t1.nl1.y = [t1.nl1.sol.Solution(1,:); 180/(pi) * t1.nl1.sol.Solution(3,:)] ;  % [x in m; theta in deg]

subplot(1,3,2)
yyaxis left
plot(t1.nl1.t, t1.nl1.y(1,:),'k', 'LineWidth', 1)
grid on
title('Cart position')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 4.5])
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,3)
plot(t1.nl1.t, t1.nl1.y(2,:),'k', 'LineWidth', 1)
grid on
title('Pendulum angle')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')


% force = 5N
t1.nl2.step.t_end = 20;
t1.nl2.step.tv = 0:0.001:t1.nl2.step.t_end;
f2=@(t) 0*(t<1) + 5*(t>=1) + -5*(t>=2);

figure ('Name','Case F=5 N', 'NumberTitle', 'off')
subplot(1,3,1)
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv), 'LineWidth', 1)
title('Input force (F=5N)')
xlabel('t (s)')
ylabel('Force (N)')

% x = [x ; x_dot; theta; theta_dot]
x_dot2 = @(t,x)...
    [
        x(2);

        -m*l*cos(x(3))/(M+m)*(((-m/(M+m))*sin(x(3))*cos(x(3))*x(4)^2 +...
        c/((M+m)*l)*cos(x(3))*x(2) - f2(t)/((M+m)*l)*cos(x(3)) - ...
        b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1- m/(M+m)*cos(x(3))^2)) + ...
        m*l*sin(x(3))/(M+m)*x(4)^2 - c/(M+m)*x(2) + f2(t)/(M+m);

        x(4);

        (-m/(M+m)*sin(x(3))*cos(x(3))*x(4)^2 + c/((M+m)*l)*cos(x(3))*x(2) - ...
        f2(t)/((M+m)*l)*cos(x(3)) - b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1 -...
        m/(M+m)*cos(x(3))^2);
    ];

t1.nl2.t_end = 20;
t1.nl2.Ode = ode;
t1.nl2.Ode.ODEFcn = @(t,x) x_dot2(t,x);
t1.nl2.Ode.InitialTime = 0;
t1.nl2.Ode.InitialValue = x0;
t1.nl2.Ode.RelativeTolerance = 1e-5 ;
t1.nl2.Ode.Solver = "ode78";
t1.nl2.sol = solve(t1.nl2.Ode, 0, t1.nl2.t_end);
t1.nl2.t = t1.nl2.sol.Time;
t1.nl2.y = [t1.nl2.sol.Solution(1,:); 180/(pi) * t1.nl2.sol.Solution(3,:)] ;

subplot(1,3,2)
yyaxis left
plot(t1.nl2.t, t1.nl2.y(1,:),'k', 'LineWidth', 1)
grid on
title('Cart position')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 22.5])
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,3)
plot(t1.nl2.t, t1.nl2.y(2,:),'k', 'LineWidth', 1)
grid on
title('Pendulum angle')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')


% force = 25N
t1.nl3.step.t_end = 20;
t1.nl3.step.tv = 0:0.001:t1.nl3.step.t_end;
f3=@(t) 0*(t<1) + 25*(t>=1) + -25*(t>=2);

figure('Name','Case F=25 N', 'NumberTitle', 'off')
subplot(1,3,1)
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv), 'LineWidth', 1)
title('Input force (F=25N)')
xlabel('t (s)')
ylabel('Force (N)')

% x = [x ; x_dot; theta; theta_dot]
x_dot3 = @(t,x)...
    [
        x(2);

        -m*l*cos(x(3))/(M+m)*(((-m/(M+m))*sin(x(3))*cos(x(3))*x(4)^2 +...
        c/((M+m)*l)*cos(x(3))*x(2) - f3(t)/((M+m)*l)*cos(x(3)) - ...
        b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1- m/(M+m)*cos(x(3))^2)) + ...
        m*l*sin(x(3))/(M+m)*x(4)^2 - c/(M+m)*x(2) + f3(t)/(M+m);

        x(4);

        (-m/(M+m)*sin(x(3))*cos(x(3))*x(4)^2 + c/((M+m)*l)*cos(x(3))*x(2) - ...
        f3(t)/((M+m)*l)*cos(x(3)) - b/(m*l^2)*x(4) + g/l*sin(x(3)))/(1 -...
        m/(M+m)*cos(x(3))^2);
    ];

t1.nl3.t_end = 20;
t1.nl3.Ode = ode;
t1.nl3.Ode.ODEFcn = @(t,x) x_dot3(t,x);
t1.nl3.Ode.InitialTime = 0;
t1.nl3.Ode.InitialValue = x0;
t1.nl3.Ode.RelativeTolerance = 1e-5 ;
t1.nl3.Ode.Solver = "ode78";
t1.nl3.Ode.SolverOptions.InitialStep= 0.001;
t1.nl3.sol = solve(t1.nl3.Ode, 0, t1.nl3.t_end);
t1.nl3.t = t1.nl3.sol.Time;
t1.nl3.y = [t1.nl3.sol.Solution(1,:); 180/(pi) * t1.nl3.sol.Solution(3,:)] ;

subplot(1,3,2)
yyaxis left
plot(t1.nl3.t, t1.nl3.y(1,:),'k', 'LineWidth', 1)
grid on
title('Cart position')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 112.5])
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,3)
plot(t1.nl3.t, t1.nl3.y(2,:),'k', 'LineWidth', 1)
grid on
title('Pendulum angle')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')


% Comparing x (cart position) responses
figure ('Name','Comparing cart position', 'NumberTitle', 'off')
subplot(1,3,1)
plot(t1.nl1.t, t1.nl1.y(1,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=1N')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 4.5])
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,2)
plot(t1.nl2.t, t1.nl2.y(1,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=5N')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 22.5])
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,3)
plot(t1.nl3.t, t1.nl3.y(1,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=25N')
xlabel('t (s)')
ylabel('x_N_L (m)')
ylim ([0 112.5])
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')

% Comparing theta responses
figure ('Name','Comparing pendulum angle', 'NumberTitle', 'off')
subplot(1,3,1)
plot(t1.nl1.t, t1.nl1.y(2,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=1N')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,2)
plot(t1.nl2.t, t1.nl2.y(2,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=5N')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')

subplot(1,3,3)
plot(t1.nl3.t, t1.nl3.y(2,:),'k', 'LineWidth', 1)
grid on
title('STEP RESPONSE F=25N')
xlabel('t (s)')
ylabel('theta_N_L (deg)')
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')


%% Same response in Simulink: integrator blocks and MATLAB Function block

% Model built with integrator blocks

t1.t13.a.sim = sim('open_loop_integrators.slx');
t1.t13.a.time = t1.t13.a.sim.tout;  % [s]

% force = 1N
t1.t13.a.f1 = t1.t13.a.sim.f1_sim;  % [N]
t1.t13.a.x1= t1.t13.a.sim.x1_sim;  % [m]
t1.t13.a.theta1 = t1.t13.a.sim.theta1_sim;  % [deg]

figure('Name','SIMULINK (Integrator blocks)','NumberTitle', 'off')
subplot(3,2,1)
plot(t1.t13.a.x1)
grid on
title('x1_{NL}', 'Interpreter', 'tex')
ylabel('x1_{NL} (m)', 'Interpreter', 'tex')
subplot(3,2,2)
plot(t1.t13.a.theta1)
grid on
title('theta1_{NL}',  'Interpreter', 'tex')
ylabel('theta1_{NL} (deg)', 'Interpreter', 'tex')

% force = 5N
t1.t13.a.f2 = t1.t13.a.sim.f2_sim;
t1.t13.a.x2= t1.t13.a.sim.x2_sim;
t1.t13.a.theta2 = t1.t13.a.sim.theta2_sim;

subplot(3,2,3)
plot(t1.t13.a.x2)
grid on
title('x2_{NL}', 'Interpreter', 'tex')
ylabel('x2_{NL}', 'Interpreter', 'tex')
subplot(3,2,4)
plot(t1.t13.a.theta2)
grid on
title('theta2_{NL}', 'Interpreter', 'tex')
ylabel('theta2_{NL} (deg)' , 'Interpreter', 'tex')

% force = 25N
t1.t13.a.f3 = t1.t13.a.sim.f3_sim;
t1.t13.a.x3= t1.t13.a.sim.x3_sim;
t1.t13.a.theta3 = t1.t13.a.sim.theta3_sim;

subplot(3,2,5)
plot(t1.t13.a.x3)
grid on
title('x3_{NL}' , 'Interpreter', 'tex')
ylabel('x3_{NL} (m)' , 'Interpreter', 'tex')
subplot(3,2,6)
plot(t1.t13.a.theta3)
grid on
title('theta3_{NL}', 'Interpreter', 'tex')
ylabel('theta3_{NL} (deg)' , 'Interpreter', 'tex')


% Model with the equations inside a MATLAB Function block, as a cross-check

t1.t13.b.sim = sim('open_loop_matlab_function.slx');
t1.t13.b.time = t1.t13.b.sim.tout;

% force = 1N
t1.t13.b.f1 = t1.t13.b.sim.f1_sim;
t1.t13.b.x1= t1.t13.b.sim.x1_sim;
t1.t13.b.theta1 = t1.t13.b.sim.theta1_sim;

figure('Name','SIMULINK (Matlab function)','NumberTitle', 'off')
subplot(3,2,1)
plot(t1.t13.b.x1,'r')
grid on
title('x1_{NL}', 'Interpreter', 'tex')
ylabel('x1_{NL} (m)', 'Interpreter', 'tex')
subplot(3,2,2)
plot(t1.t13.b.theta1,'r')
grid on
title('theta1_{NL}',  'Interpreter', 'tex')
ylabel('theta1_{NL} (deg)', 'Interpreter', 'tex')

% force = 5N
t1.t13.b.f2 = t1.t13.b.sim.f2_sim;
t1.t13.b.x2= t1.t13.b.sim.x2_sim;
t1.t13.b.theta2 = t1.t13.b.sim.theta2_sim;

subplot(3,2,3)
plot(t1.t13.b.x2,'r')
grid on
title('x2_{NL}', 'Interpreter', 'tex')
ylabel('x2_{NL}', 'Interpreter', 'tex')
subplot(3,2,4)
plot(t1.t13.b.theta2,'r')
grid on
title('theta2_{NL}', 'Interpreter', 'tex')
ylabel('theta2_{NL} (deg)' , 'Interpreter', 'tex')

% force = 25N
t1.t13.b.f3 = t1.t13.b.sim.f3_sim;
t1.t13.b.x3= t1.t13.b.sim.x3_sim;
t1.t13.b.theta3 = t1.t13.b.sim.theta3_sim;

subplot(3,2,5)
plot(t1.t13.b.x3,'r')
grid on
title('x3_{NL}' , 'Interpreter', 'tex')
ylabel('x3_{NL} (m)' , 'Interpreter', 'tex')
subplot(3,2,6)
plot(t1.t13.b.theta3,'r')
grid on
title('theta3_{NL}', 'Interpreter', 'tex')
ylabel('theta3_{NL} (deg)' , 'Interpreter', 'tex')




%% Linearised model about theta = pi: transfer functions, poles, zeros and Bode diagrams

% Outputs are x [m] and the angle variation theta - pi [rad]; the input is F [N]
t1.L.A = [0 1 0 0; 0 -c/M -m*g/M -b/(M*l); 0 0 0 1; 0 -c/(M*l) -(M+m)*g/(M*l) -b*(M+m)/(M*m*l^2)];
t1.L.B = [0; 1/M; 0; 1/(M*l)];
t1.L.C = [1 0 0 0; 0 0 1 0];
t1.L.D = [0; 0];


[t1.L.num, t1.L.den] = ss2tf(t1.L.A, t1.L.B, t1.L.C, t1.L.D);

% ss2tf leaves round-off where a coefficient should be zero, which would add spurious
% poles and zeros. The test also zeroes negative coefficients (harmless with these data)
for jj = 1:length(t1.L.num)
  if t1.L.num(1,jj) < 1e-7
     t1.L.num(1,jj) = 0;
  end

  if t1.L.num(2,jj) < 1e-7
     t1.L.num(2,jj) = 0;
  end

  if t1.L.den(jj) < 1e-7
     t1.L.den(jj) = 0;
  end
end


% transfer function G(x-u)
t1.L.Gx = tf(t1.L.num(1,:), t1.L.den);
% transfer function G(theta-u)
t1.L.Gtheta = tf(t1.L.num(2,:), t1.L.den);


% pole-zero maps
figure ('Name','Pole-zero map of G(x-u)', 'NumberTitle', 'off')
 pzmap(t1.L.Gx)
figure ('Name','Pole-zero map of G(theta-u)', 'NumberTitle', 'off')
 pzmap(t1.L.Gtheta)


% exact Bode diagrams
figure ('Name','Bode of G(x-u)', 'NumberTitle', 'off')
t1.L.k1=bodeplot(t1.L.Gx);
setoptions(t1.L.k1, 'FreqUnits', 'rad/s')

figure ('Name','Bode of G(theta-u)', 'NumberTitle', 'off')
t1.L.k2=bodeplot(t1.L.Gtheta);
setoptions(t1.L.k2, 'FreqUnits', 'rad/s')


% asymptotic Bode diagrams drawn over the exact ones
asymptotic_bode(t1.L.Gx);
asymptotic_bode(t1.L.Gtheta);


%% Linear against nonlinear response

% The linear state is the deviation from the equilibrium at theta = pi, so 180 deg
% is added back to the angle before comparing

% force 1N
t1.l1.Ode = ode;
t1.l1.Ode.ODEFcn = @(t,x) t1.L.A*x + t1.L.B*f1(t);
t1.l1.Ode.InitialTime = 0;
t1.l1.Ode.InitialValue = [0;0;0;0];
t1.l1.Ode.RelativeTolerance = 1e-5 ;
t1.l1.Ode.Solver = "ode78";
t1.l1.sol = solve(t1.l1.Ode,0,20);
t1.l1.t = t1.l1.sol.Time;
t1.l1.y = [t1.L.C(1,:)*t1.l1.sol.Solution; 180/pi * t1.L.C(2,:)*t1.l1.sol.Solution+180];  % [x in m; theta in deg]

figure ('Name','Comparison between nonlinear and linear F=1N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.nl1.t, t1.nl1.y(1,:),'r', 'LineWidth', 3)
title('Cart position, F = 1 N')
xlabel('t (s)')
ylabel('x (m)')
ylim([0 4.5])
grid on
hold on
plot(t1.l1.t, t1.l1.y(1,:),'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.nl1.t, t1.nl1.y(2,:),'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 1 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.l1.t, t1.l1.y(2,:),'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');


% force 5N
t1.l2.Ode = ode;
t1.l2.Ode.ODEFcn = @(t,x) t1.L.A*x + t1.L.B*f2(t);
t1.l2.Ode.InitialTime = 0;
t1.l2.Ode.InitialValue = [0;0;0;0];
t1.l2.Ode.RelativeTolerance = 1e-5 ;
t1.l2.Ode.Solver = "ode78";
t1.l2.sol = solve(t1.l2.Ode,0,20);
t1.l2.t = t1.l2.sol.Time;
t1.l2.y = [t1.L.C(1,:)*t1.l2.sol.Solution; 180/pi * t1.L.C(2,:)*t1.l2.sol.Solution+180];

figure ('Name','Comparison between nonlinear and linear F=5N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.nl2.t, t1.nl2.y(1,:),'r', 'LineWidth', 3)
title('Cart position, F = 5 N')
xlabel('t (s)')
ylabel('x (m)')
ylim ([0 22.5])
grid on
hold on
plot(t1.l2.t, t1.l2.y(1,:),'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.nl2.t, t1.nl2.y(2,:),'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 5 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.l2.t, t1.l2.y(2,:),'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');


% force 25N
t1.l3.Ode = ode;
t1.l3.Ode.ODEFcn = @(t,x) t1.L.A*x + t1.L.B*f3(t);
t1.l3.Ode.InitialTime = 0;
t1.l3.Ode.InitialValue = [0;0;0;0];
t1.l3.Ode.RelativeTolerance = 1e-5 ;
t1.l3.Ode.Solver = "ode78";
t1.l3.sol = solve(t1.l3.Ode,0,20);
t1.l3.t = t1.l3.sol.Time;
t1.l3.y = [t1.L.C(1,:)*t1.l3.sol.Solution; 180/pi * t1.L.C(2,:)*t1.l3.sol.Solution+180];

figure ('Name','Comparison between nonlinear and linear F=25N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.nl3.t, t1.nl3.y(1,:),'r', 'LineWidth', 3)
title('Cart position, F = 25 N')
xlabel('t (s)')
ylabel('x (m)')
ylim ([0 112.5])
grid on
hold on
plot(t1.l3.t, t1.l3.y(1,:),'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.nl3.t, t1.nl3.y(2,:),'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 25 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.l3.t, t1.l3.y(2,:),'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');


%% Linear against nonlinear response in Simulink

t1.t16.sim = sim('open_loop_linear.slx');
t1.t16.time = t1.t16.sim.tout;  % [s]

% xL1..3 and thetaL1..3: linear responses to the 1, 5 and 25 N forces
t1.t16.x1= t1.t16.sim.xL1_sim;  % [m]
t1.t16.theta1 = t1.t16.sim.thetaL1_sim;  % [deg]

t1.t16.x2= t1.t16.sim.xL2_sim;
t1.t16.theta2 = t1.t16.sim.thetaL2_sim;

t1.t16.x3= t1.t16.sim.xL3_sim;
t1.t16.theta3 = t1.t16.sim.thetaL3_sim;

% force 1N
figure ('Name','SIMULINK comparison between nonlinear and linear F=1N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.t13.a.x1, 'r','LineWidth', 3)
title('Cart position, F = 1 N')
xlabel('t (s)')
ylabel('x (m)')
ylim([0 4.5])
grid on
hold on
plot(t1.t16.x1,'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.t13.a.theta1,'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 1 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.t16.theta1,'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl1.step.tv,f1(t1.nl1.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

% force 5N
figure ('Name','SIMULINK comparison between nonlinear and linear F=5N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.t13.a.x2,'r', 'LineWidth', 3)
title('Cart position, F = 5 N')
xlabel('t (s)')
ylabel('x (m)')
ylim ([0 22.5])
grid on
hold on
plot(t1.t16.x2,'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.t13.a.theta2,'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 5 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.t16.theta2,'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl2.step.tv,f2(t1.nl2.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

% force 25N
figure ('Name','SIMULINK comparison between nonlinear and linear F=25N', 'NumberTitle', 'off')
subplot(1,2,1)
plot(t1.t13.a.x3,'r', 'LineWidth', 3)
title('Cart position, F = 25 N')
xlabel('t (s)')
ylabel('x (m)')
ylim ([0 112.5])
grid on
hold on
plot(t1.t16.x3,'k--', 'LineWidth',3)
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

subplot(1,2,2)
plot(t1.t13.a.theta3,'r', 'LineWidth', 1.5)
title('Pendulum angle, F = 25 N')
xlabel('t (s)')
ylabel('theta (deg)')
grid on
hold on
plot(t1.t16.theta3,'k--', 'LineWidth',1.5)
yyaxis right
plot(t1.nl3.step.tv,f3(t1.nl3.step.tv),'-.')
ylabel('Force (N)')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');

%% Pendulum upright (theta = 0), no friction: open loop and proportional control

% State-space matrices linearised about x_eq = [0; 0; 0; 0].
% u is the control force and d a disturbance force, both on the cart [N].
% From here on theta is positive when the pendulum leans towards negative x,
% opposite to the equations of the first part.
t2.A = [0 1 0 0; 0 0 m*g/M 0; 0 0 0 1; 0 0 (M+m)*g/(M*l) 0];
t2.B_u = [0; 1/M; 0; 1/(M*l)];
t2.B_d = [0; 1/M; 0; 1/(M*l)];
t2.C = [1 0 0 0; 0 0 1 0];
t2.D_u = [0; 0];
t2.D_d = [0; 0];
c = 0;
b = 0;


% transfer function G(theta-u)
[t2.num, t2.den] = ss2tf(t2.A, t2.B_u, t2.C, t2.D_u);

t2.G = tf(t2.num(2,:), t2.den);  % second output is theta

% open-loop pole-zero map
 figure('Name','Open loop TF pole zero map', 'NumberTitle', 'off')
 pzmap(t2.G)
 title('G_{\theta u}(s) pole-zero map')


% Proportional control: only the angle is fed back, so the cart position is not regulated

% root locus of G
[t2.r,t2.kout] = rlocus(t2.G);
rlocus(t2.G)


% Smallest gain of the root-locus grid with both poles on the imaginary axis [N/rad];
% the analytical threshold is (M+m)*g
t2.Kp_min = t2.kout(find(real(t2.r(1,:))==0 & real(t2.r(2,:))==0,1));
fprintf('Kp minimum value for marginal stability: %.4f\n',t2.Kp_min)

%% PD control of the angle: gain design and nonlinear response to a disturbance

% controllability check (rank 4: full)
rank(ctrb(t2.A,t2.B_u)) ;

% design values, inside the requirements of overshoot < 20 % and peak time < 1 s
t2.overshoot = 0.19 ;  % [-]
t2.peak_time = 0.9 ;  % [s]

% second-order formulas: damping ratio [-] and natural frequency [rad/s] from the design values
t2.csi = -log(t2.overshoot) / sqrt(pi^2 + (log(t2.overshoot))^2) ;
t2.wn = pi/(t2.peak_time*sqrt(1-t2.csi^2)) ;

t2.kd = +(2*M*l*t2.csi*t2.wn) ;  % [N s/rad]
t2.kp = +(M*l*t2.wn^2 + (M+m)*g) ;  % [N/rad]

s = tf('s');
t2.R = t2.kp + t2.kd*s;  % PD regulator
t2.Gpd= t2.G / (1 + t2.R*t2.G);  % closed loop from disturbance d to theta


% closed-loop pole-zero map
figure('Name','Closed loop TF pole zero map', 'NumberTitle', 'off')
pzmap(t2.Gpd)
title('G_{\theta d}(s) pole-zero map')

% Nonlinear response to a disturbance pulse of 1 N lasting 0.1 s

t2.d= @(t) (1*(t>=0) + -1*(t>=0.1));  % [N]
t2.u = @(t,x) (-t2.kp*x(3,:) - t2.kd*x(4,:));  % control force [N]

% frictionless nonlinear equations of the cart-pendulum
t2.PD.x_dot = @(t,x)...
    [
        x(2);

        ( -(m^2*l*cos(x(3))^2*sin(x(3))) / ( (M+m)*(M+m*sin(x(3))^2) ) - ...
        m*l*sin(x(3))/(M+m) ) * x(4)^2 + m*g*sin(x(3))*cos(x(3))/(M + m*sin(x(3))^2)...
        + ( t2.u(t,x) + t2.d(t) )/(M + m*sin(x(3))^2);

        x(4);

        ( (-m*cos(x(3))*sin(x(3)))/(M+m*sin(x(3))^2) )*x(4)^2 + ...
        (M+m)*g*sin(x(3))/(M*l + m*l*sin(x(3))^2) + ( cos(x(3))/(M*l + ...
        m*l*sin(x(3))^2))*(t2.u(t,x) + t2.d(t));
    ];

t2.PD.t_end = 5;
t2.PD.Ode = ode;
t2.PD.Ode.ODEFcn = @(t,x) t2.PD.x_dot(t,x);
t2.PD.Ode.InitialTime = 0;
t2.PD.Ode.InitialValue = [0;0;0;0];
t2.PD.Ode.Solver = "ode78";
% Known error: this sets t1.nl1.Ode, so t2.PD.Ode keeps the default tolerance 1e-3
t1.nl1.Ode.RelativeTolerance = 1e-5 ;
t2.PD.sol = solve(t2.PD.Ode, 0, t2.PD.t_end);
t2.PD.t = t2.PD.sol.Time;
t2.PD.y = [t2.PD.sol.Solution(1,:); 180/(pi) * t2.PD.sol.Solution(3,:)] ;

figure('Name','Nonlinear closed-loop time response', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t2.PD.t,t2.PD.y(1,:))  % x
xlabel('t')
ylabel('$x(m)$', 'Interpreter', 'latex')
title('x PD controller')
subplot(2,2,2)
plot(t2.PD.t,t2.PD.y(2,:))  % theta
xlabel('t')
ylabel('$\theta(deg)$', 'Interpreter', 'latex')
title('theta PD controller')
subplot(2,2,3)
plot(t2.PD.t,t2.PD.sol.Solution(2,:))  % xdot
xlabel('t')
ylabel('$\dot{x}(m/s)$', 'Interpreter', 'latex')
title('xdot PD controller')
subplot(2,2,4)
plot(t2.PD.t,t2.PD.sol.Solution(4,:))  % thetadot
xlabel('t')
ylabel('$\dot{\theta}(rad/s)$', 'Interpreter', 'latex')
title('thetadot PD controller')

% control force
figure('Name','Time history of control force u', 'NumberTitle', 'off')
plot(t2.PD.t, t2.u(t2.PD.t,t2.PD.sol.Solution))
xlabel('t')
ylabel('$u (N)$', 'interpreter', 'latex')


% same closed loop in Simulink
t2.PD.sim = sim('closed_loop_pd.slx');
t2.PD.sim.time = t2.PD.sim.tout;
t2.PD.sim.x = t2.PD.sim.x_sim;
t2.PD.sim.theta = t2.PD.sim.theta_sim;


figure('Name','SIMULINK Nonlinear closed-loop time response', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t2.PD.sim.x)
title('SIMULINK x PD controller')
xlabel('t')
ylabel('$x(m)$', 'Interpreter', 'latex')
subplot(2,2,2)
plot(t2.PD.sim.theta)
title('SIMULINK theta PD controller')
xlabel('t')
ylabel('$\theta(deg)$', 'Interpreter', 'latex')
subplot(2,2,4)
plot(t2.PD.sim.theta_dot)
title('SIMULINK theta_dot PD controller')
xlabel('t')
ylabel('$\dot{\theta}(rad/s)$', 'Interpreter', 'latex')
subplot(2,2,3)
plot(t2.PD.sim.x_dot)
title('SIMULINK x_dot PD controller')
xlabel('t')
ylabel('$\dot{x}(m/s)$', 'Interpreter', 'latex')

% control force
figure('Name','Time history of control force u', 'NumberTitle', 'off')
plot(t2.PD.sim.u_sim)
xlabel('t')
ylabel('$u (N)$', 'interpreter', 'latex')

%% Animation of the PD-controlled cart and pendulum
figure('Name','SIMULINK Nonlinear closed-loop time response - ANIMATION', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t2.PD.sim.x)
title('SIMULINK x PD controller')
xlabel('t')
ylabel('$x(m)$', 'Interpreter', 'latex')
subplot(2,2,2)
plot(t2.PD.sim.theta)
title('SIMULINK theta PD controller')
xlabel('t')
ylabel('$\theta(deg)$', 'Interpreter', 'latex')
x_data = t2.PD.sim.x.Data;
theta_data = t2.PD.sim.theta.Data;
t = t2.PD.sim.time;

ax = subplot(2,2,4);
title(ax, 'SIMULINK ANIMATION');
L = 0.75;  % pendulum length [m]
w = 0.5;  % drawn cart width [m]
h = 0.2;  % drawn cart height [m]

% first frame
theta_rad = pi/180 * theta_data(1);
px = x_data(1) - L * sin(theta_rad);
py = L * cos(theta_rad);

cla(ax);
hold(ax, 'on');
axis(ax, 'equal');
axis(ax, [-1 1 -1 1]);

% created once and then moved, which is faster than redrawing every frame
base_rect = rectangle(ax, 'Position', [x_data(1) - w/2, -h, w, h], 'FaceColor', [0 0.5 1]);
pend_line = plot(ax, [x_data(1) px], [0 py], 'k-', 'LineWidth', 2);
pend_tip  = plot(ax, px, py, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel(ax, 'x');
ylabel(ax, 'y');

for i = 1:length(x_data)
    theta_rad = pi/180 * theta_data(i);
    px = x_data(i) - L * sin(theta_rad);
    py = L * cos(theta_rad);

    base_rect.Position = [x_data(i) - w/2, -h, w, h];
    pend_line.XData = [x_data(i) px];
    pend_line.YData = [0 py];
    pend_tip.XData = px;
    pend_tip.YData = py;

    title(ax, sprintf('x = %.2f m | θ = %.1f°', x_data(i), theta_data(i)));
    drawnow
    pause(0.08);  % [s], slows the animation enough to follow it
end


%% Full-state feedback by pole placement

% linear closed-loop model with PD feedback of the angle only
t2.PD.A_ps = (t2.A - t2.B_u*[0, 0, t2.kp, t2.kd]);
t2.PD.B_d = [0; 1/M; 0; 1/(M*l)];
t2.PD.C = [1 0 0 0; 0 0 1 0];
t2.PD.D_u = [0; 0];
t2.PD.D_d = [0; 0];

% open- and closed-loop poles: the PD on the angle cannot move the two poles of
% x and x_dot at the origin
eig(t2.A)
eig(t2.PD.A_ps)


% Four choices of closed-loop poles. All keep the complex pair of the PD design and
% move the other two. The full-state feedback is simulated on the linear model only.
t2.PD_FS.K = [];

for ii=1:4
    switch ii
        case 1
            poles = [-0.1 -0.2 -1.85+3.49i -1.85-3.49i];       % too slow

        case 2
            poles = [-1 -1.5 -1.85+3.49i -1.85-3.49i];    % acceptable

        case 3
            poles = [-5 -10 -1.85+3.49i -1.85-3.49i];         % selected

        case 4
            poles = [-50 -100 -1.85+3.49i -1.85-3.49i];     % too aggressive

    end

    % gains on [x, x_dot, theta, theta_dot] in [N/m, N s/m, N/rad, N s/rad]
     t2.PD_FS.K(ii,:) = place(t2.A, t2.B_u, poles);

     % response to the same disturbance pulse
        t2.PD_FS.t_end = 5;  % [s]
        t2.PD_FS.Ode = ode;
        t2.PD_FS.Ode.ODEFcn = @(t,x) t2.A*x + t2.B_u*(-t2.PD_FS.K(ii,:)*x) + t2.B_d*t2.d(t);
        t2.PD_FS.Ode.InitialTime = 0;
        t2.PD_FS.Ode.InitialValue = [0;0;0;0];
        t2.PD_FS.Ode.Solver = "ode78";
        t2.PD_FS.Ode.RelativeTolerance = 1e-5 ;
        t2.PD_FS.sol = solve(t2.PD_FS.Ode, 0, t2.PD_FS.t_end);
        t2.PD_FS.t = t2.PD_FS.sol.Time;
        t2.PD_FS.y = [t2.PD_FS.sol.Solution(1,:); t2.PD_FS.sol.Solution(2,:);...
            180/(pi) * t2.PD_FS.sol.Solution(3,:); t2.PD_FS.sol.Solution(4,:)] ;

        t2.PD_FS.u = -t2.PD_FS.K(ii,:) * t2.PD_FS.sol.Solution;  % control force [N]

        % states
        figure('Name', sprintf('FS Linear closed-loop time response, POLES %d', ii), 'NumberTitle', 'off')
        subplot(2,2,1)
        plot(t2.PD_FS.t,t2.PD_FS.y(1,:))  % x
        xlabel('t')
        ylabel('$x(m)$', 'Interpreter', 'latex')
        title('x PD (Full State) controller')
        subplot(2,2,2)
        plot(t2.PD_FS.t,t2.PD_FS.y(2,:))  % xdot
        xlabel('t')
        ylabel('$\dot{x}(m/s)$', 'Interpreter', 'latex')
        title('xdot PD (Full State) controller')
        subplot(2,2,3)
        plot(t2.PD_FS.t,t2.PD_FS.y(3,:))  % theta
        xlabel('t')
        ylabel('$\theta(deg)$', 'Interpreter', 'latex')
        title('theta PD (Full State) controller')
        subplot(2,2,4)
        plot(t2.PD_FS.t,t2.PD_FS.y(4,:))  % thetadot
        xlabel('t')
        ylabel('$\dot{\theta}(rad/s)$', 'Interpreter', 'latex')
        title('thetadot PD (Full State) controller')
        % control effort
        figure('Name', sprintf('PD (Full State) control force u, POLES %d', ii), 'NumberTitle', 'off')
        plot(t2.PD_FS.t, t2.PD_FS.u)
        xlabel('t')
        ylabel('$u (N)$', 'Interpreter', 'latex')

        % power as |force * cart velocity| [W], to compare the actuator demand
        t2.PD_FS.pw = abs(t2.PD_FS.u .* t2.PD_FS.y(2,:)) ;
        figure('Name', sprintf('PD (Full State) POWER, POLES %d', ii))
        plot(t2.PD_FS.t,t2.PD_FS.pw)
        ylabel('$Power (W)$', 'Interpreter', 'latex')

        % control energy [J]
        t2.PD_FS.en(ii) = trapz(t2.PD_FS.t, t2.PD_FS.pw);


end

% to make specific observations
 % poles = [aa bb -1.85+3.49i -1.85-3.49i];
 % t2.PD_FS.K = place(t2.A, t2.B_u, poles);
 % [Vett, Val] = eig(t2.A-t2.B_u*t2.PD_FS.K);
 % diag(real(Val))   % to see the order of the poles
 % Vett(:,x)   % changing x to analyse how a particular pole affects the related eigenvector components

% plotting the x acceleration
% figure
% acc = gradient(t2.PD_FS.y(2,:), t2.PD_FS.t);
% plot(t2.PD_FS.t, acc)


%% Local functions

function asymptotic_bode(sys)

    % asymptotic_bode
    % Plots the asymptotic Bode diagram (magnitude and phase) over the exact one.
    %
    % INPUT
    %   sys      single-input single-output LTI system
    %
    % OUTPUT
    %   figure   magnitude [dB] and phase [deg] against frequency [rad/s]

    [z,p,rho] = zpkdata(sys);

    % z{1} = sort(z{1},'ComparisonMethod','abs');
    % p{1} = sort(p{1},'ComparisonMethod','abs');

    % generalised gain
    k = rho*prod(-z{1}(z{1}~=0))/prod(-p{1}(p{1}~=0));

    % net number of poles at the origin, which sets the low-frequency asymptotes
    g = sum(p{1}==0)-sum(z{1}==0);

    if k >0
        fase = @(w) 0 - g*90;  % [deg]
    else
        fase = @(w) -180 - g*90;
    end
    mod = @(w) -20*g*log10(w) + 20*log10(abs(k));  % [dB]

    % each pole changes slope and phase from its corner frequency on
    for ii = 1:length(p{1})
        if p{1}(ii) ~= 0
            mod = @(w) mod(w) - (-20*log10(abs(p{1}(ii))) + 20*log10(w)).*(w>=abs(p{1}(ii)));
            if real(p{1}(ii)) > 0
                fase = @(w) fase(w) + 90.*(w>=abs(p{1}(ii)));
            else
                fase = @(w) fase(w) - 90.*(w>=abs(p{1}(ii)));
            end

        end
    end

    % same for each zero, with opposite sign
    for ii = 1:length(z{1})
        if z{1}(ii) ~= 0
            mod = @(w) mod(w) + (-20*log10(abs(z{1}(ii))) + 20*log10(w)).*(w>=abs(z{1}(ii)));
            if real(z{1}(ii)) > 0
                fase = @(w) fase(w) - 90.*(w>=abs(z{1}(ii)));
            else
                fase = @(w) fase(w) + 90.*(w>=abs(z{1}(ii)));
            end
        end
    end


    % exact response, with the asymptotes on a finer frequency grid
    [mag,phase,wout] = bode(sys);
    wint=logspace(log10(wout(1)),log10(wout(end)),10*length(wout));
    modval = mod(wint);
    faseval = fase(wint);
    figure ('Name','Bode of G', 'NumberTitle', 'off')
    subplot(2,1,1)
    semilogx(wout,20*log10(squeeze(mag)),wint,modval,'LineWidth',1)
    legend('real','asymptotic')
    xlabel('frequency[rad/s]')
    ylabel('magnitude[dB]')
    subplot(2,1,2)
    % bode may return the phase shifted by multiples of 90 deg: align it with the asymptotes
    phase_in = phase(1,1,1);
    phase_v = -360:90:360;
    [~,k] = min(abs(phase_v - phase_in));
    phase_bode = squeeze(phase) - (phase_v(k) - faseval(1));
    semilogx(wout,phase_bode,wint,faseval, 'LineWidth',1)
    legend('real','asymptotic')
    xlabel('frequency[rad/s]')
    ylabel('phase[deg]')
end

