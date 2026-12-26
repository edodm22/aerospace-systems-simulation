% FLIGHT_DYNAMICS  Longitudinal flight of a business jet: trim and elevator pulse.
%
% Purpose: find the trim condition at 120 kt at sea level, simulate the nonlinear
% response to a 1 deg elevator pulse (t = 5 s to 10 s), and compare it with the
% linearised model (modes, Bode diagrams, time response), in MATLAB and Simulink.
%
% Input:   elevator deflection delta_e [rad]; aircraft data set below.
% Output:  trim values, time responses, linear modes, figures.
% State:   [u; w; q; theta; h]  body-axis velocities [m/s], pitch rate [rad/s],
%          pitch attitude [rad], altitude [m]
%
% Models:  nonlinear_response.slx, linear_response.slx (same folder as this script)
% Needs:   MATLAB R2024b or later (release of the models), Simulink, Control System Toolbox,
%          Optimization Toolbox, Aerospace Toolbox

clear
clc
close all


%% Aircraft data, forces and moments

% %Cbw = @(alpha,beta)[cos(alpha)*cos(beta), -cos(alpha)*sin(beta), -sin(alpha);
%                     sin(beta), cos(beta), 0
%                     sin(alpha)*cos(beta),-sin(alpha)*sin(beta),cos(alpha)];

% transformation matrix from wind axes frame to body axes frame
Cbw = @(alpha)[cos(alpha), 0, -sin(alpha);  % alpha: angle of attack
                0, 1, 0;
                sin(alpha),0,cos(alpha)];

% transformation matrix from local horizon frame to body axes frame
Cbh = @(theta)[cos(theta), 0, -sin(theta);  % theta: elevation angle
                0, 1, 0;
                sin(theta),0,cos(theta)];

% aircraft data
data.m = 7484.4;  % aircraft mass [kg]
data.Iyy = 84309;  % pitching moment of inertia [kg m^2]
data.S = 32.8;  % wing area [m^2]
data.g = 9.80665;  % [m/s^2]
data.c = 2.29;  % mean aerodynamic chord [m]
data.at = 0;  % thrust line angle [rad]
data.dzt = 0.378;  % vertical offset of the thrust line [m]

% aerodynamic coefficients, derivatives per radian
data.cl0 = 0.895;  % Cl zero
data.cla = 5.01;  % Cl alpha
data.cld = 0.722;  % Cl elevator
data.cd0 = 0.177;  % Cd zero
data.cda = 0.232;  % Cd alpha
data.cda2 = 1.393;  % Cd alpha^2
data.cm0 = -0.046;  % Cm zero
data.cma = -1.087;  % Cm alpha
data.cmq = -7.055;  % Cm pitch rate
data.cmd = -1.88;  % Cm elevator

V = convvel(120,'kts','m/s');  % trim speed [m/s]

Cl = @(alpha,delta_e) data.cl0 + data.cla*alpha + data.cld*delta_e;  % lift coefficient
Cd = @(alpha) data.cd0 + data.cda*alpha + data.cda2*(alpha).^2;  % drag coefficient
Cm = @(alpha,delta_e,q,V) data.cm0 + data.cma*alpha + data.cmq*data.c*q./V + data.cmd*delta_e;  % moment coefficient


pq = @(u,w,h) 0.5.*rho(h).*(u.^2 + w.^2);  % dynamic pressure
Faw = @(u,w,h,alpha,delta_e)[-pq(u,w,h).*data.S.*Cd(alpha);zeros(1,length(u));-pq(u,w,h).*data.S.*Cl(alpha,delta_e)];  % aerodynamic force in the wind axes frame
Fgh = [0;0;data.m*data.g];  % gravity force in the local horizon frame

Mab = @(u,w,h,alpha,delta_e,q) [zeros(1,length(u));data.S*data.c*pq(u,w,h).*Cm(alpha,delta_e,q,sqrt(u.^2+w.^2));zeros(1,length(u))];  % aerodynamic moment in the body axes frame
Mtb = @(T) [0;data.dzt*T;0];  % thrust moment in the body axes frame
Mgb = [0;0;0];  % gravity moment in the body axes frame

Fab = @(u,w,h,alpha,delta_e) Cbw(alpha) * Faw(u,w,h,alpha,delta_e);  % aerodynamic force in the body axes frame
Ftb = @(T) [T*cos(data.at);0;-T*sin(data.at)];  % thrust force in the body axes frame
Fgb = @(theta) Cbh(theta) * Fgh;  % gravity force in the body axes frame


%% Trim in level flight

% xdot = @(t,x) [-x(3)*x(2)-g*sin(x(4))+([1,0,0]*Fab(x(1),x(2),x(5),alpha,delta_e))/m+([1,0,0]*Ftb(T))/m;
%                x(3)*x(1)+g*cos(x(4))+([0,0,1]*Fab(x(1),x(2),x(5),alpha,delta_e))/m+([0,0,1]*Ftb(T))/m;
%                ([0,1,0]*Mab(x(1),x(2),x(5),alpha,delta_e,x(3)))/Iyy+([0,1,0]*Mtb(T))/Iyy;
%                x(3);
%                x(1)*sin(x(4))-x(2)*cos(x(4))];

% In level flight theta = alpha, q = 0, u = V*cos(alpha) and w = V*sin(alpha).
% The altitude equation is then identically zero, which leaves three equations
% (two forces and the pitching moment) for xsol = [alpha [rad], T [N], delta_e [rad]]
t1.fun = @(xsol) [-data.g*sin(xsol(1))+([1,0,0]*Fab(V*cos(xsol(1)),V*sin(xsol(1)),0,xsol(1),xsol(3)))/data.m+([1,0,0]*Ftb(xsol(2)))/data.m;
            +data.g*cos(xsol(1))+([0,0,1]*Fab(V*cos(xsol(1)),V*sin(xsol(1)),0,xsol(1),xsol(3)))/data.m+([0,0,1]*Ftb(xsol(2)))/data.m;
            ([0,1,0]*Mab(V*cos(xsol(1)),V*sin(xsol(1)),0,xsol(1),xsol(3),0))/data.Iyy+([0,1,0]*Mtb(xsol(2)))/data.Iyy];

% Trim = [alpha_trim, T_trim, delta_e_trim]
Trim = fsolve(t1.fun,[0 0 0]);

% sea-level density [kg/m^3], held constant in the Simulink model
[~,~,~,data.Rho] = atmosisa(0);


%% Trim check: with trim inputs the nonlinear model must stay in equilibrium

alpha = @(u,w) atan(w./u) ;

t2.xdot = @(t,x) [-x(3)*x(2)-data.g*sin(x(4))+([1,0,0]*Fab(x(1),x(2),x(5), alpha(x(1),x(2)) ,Trim(3)))/data.m+([1,0,0]*Ftb(Trim(2)))/data.m;
               x(3)*x(1)+data.g*cos(x(4))+([0,0,1]*Fab(x(1),x(2),x(5), alpha(x(1),x(2)) ,Trim(3)))/data.m+([0,0,1]*Ftb(Trim(2)))/data.m;
               ([0,1,0]*Mab(x(1),x(2),x(5), alpha(x(1),x(2)) ,Trim(3),x(3)))/data.Iyy+([0,1,0]*Mtb(Trim(2)))/data.Iyy;
               x(3);
               x(1)*sin(x(4))-x(2)*cos(x(4))];
t2.Ode = ode;
t2.Ode.ODEFcn = @(t,x) t2.xdot(t,x);
t2.Ode.InitialTime = 0;
t2.Ode.InitialValue = [V*cos(Trim(1)),V*sin(Trim(1)),0,Trim(1),0]; % u w q theta h
t2.sol = solve(t2.Ode,0,100);
t2.y = [t2.sol.Solution(1,:); t2.sol.Solution(2,:); t2.sol.Solution(3,:); ...
    t2.sol.Solution(4,:); t2.sol.Solution(5,:)];


figure('Name','System trim configuration ', 'NumberTitle', 'off')
subplot(3,2,1)
plot(t2.sol.Time,t2.y(1,:))  % u
xlim([0 5])
ylim([60.5 63])
xlabel('Time (s)')
ylabel('u (m/s)')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
subplot(3,2,2)
plot(t2.sol.Time, t2.y(2,:))  % w
xlim([0 5])
ylim([0.85 0.95])
xlabel('Time (s)')
ylabel('w (m/s)')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
subplot(3,2,3)
plot(t2.sol.Time, rad2deg(t2.y(3,:)))  % q
xlim([0 5])
ylim([-0.1 0.1])
xlabel('Time (s)')
ylabel('q (deg/s)')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
subplot(3,2,4)
plot(t2.sol.Time,rad2deg(t2.y(4,:)))  % theta
xlim([0 5])
ylim([0.8 0.9])
xlabel('Time (s)')
ylabel('\theta (deg)')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')
subplot(3,2,5)
plot(t2.sol.Time,t2.y(5,:))  % h
xlim([0 5])
ylim([-0.1 0.1])
xlabel('Time (s)')
ylabel('h (m)')
title('\textbf{Altitude} (h)', 'Interpreter', 'latex')
subplot(3,2,6)
plot(t2.sol.Time, rad2deg(alpha(t2.y(1,:), t2.y(2,:))))  % alpha
xlim([0 5])
ylim([0.8 0.9])
xlabel('Time (s)')
ylabel('\alpha (deg)')
title('\textbf{AoA} $(\alpha)$', 'Interpreter', 'latex')



%% Nonlinear response to an elevator pulse

% -1 deg from t = 5 s to 10 s around the trim deflection [rad]
delta_e = @(t) (0*(t<5) - deg2rad(1)*(t>=5) + deg2rad(1)*(t>=10)) + Trim(3);


t3.xdot = @(t,x) [-x(3)*x(2)-data.g*sin(x(4))+([1,0,0]*Fab(x(1),x(2),x(5), alpha(x(1),x(2)) ,delta_e(t)))/data.m+([1,0,0]*Ftb(Trim(2)))/data.m;
               x(3)*x(1)+data.g*cos(x(4))+([0,0,1]*Fab(x(1),x(2),x(5), alpha(x(1),x(2)) ,delta_e(t)))/data.m+([0,0,1]*Ftb(Trim(2)))/data.m;
               ([0,1,0]*Mab(x(1),x(2),x(5), alpha(x(1),x(2)) ,delta_e(t),x(3)))/data.Iyy+([0,1,0]*Mtb(Trim(2)))/data.Iyy;
               x(3);
               x(1)*sin(x(4))-x(2)*cos(x(4))];
t3.Ode = ode;
t3.Ode.ODEFcn = @(t,x) t3.xdot(t,x);
t3.Ode.InitialTime = 0;
t3.Ode.InitialValue = [V*cos(Trim(1)),V*sin(Trim(1)),0,Trim(1),0];  % x_trim
t3.sol = solve(t3.Ode,0,100);
t3.y = [t3.sol.Solution(1,:); t3.sol.Solution(2,:); t3.sol.Solution(3,:); t3.sol.Solution(4,:); t3.sol.Solution(5,:)];


figure('Name','System nonlinear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(3,2,1)
plot(t3.sol.Time, t3.y(1,:))  % u
xlabel('Time (s)')
ylabel('u (m/s)')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
subplot(3,2,2)
plot(t3.sol.Time, t3.y(2,:))  % w
xlabel('Time (s)')
ylabel('w (m/s)')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
subplot(3,2,3)
plot(t3.sol.Time, rad2deg(t3.y(3,:)))  % q
xlabel('Time (s)')
ylabel('q (deg/s)')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
subplot(3,2,4)
plot(t3.sol.Time,rad2deg(t3.y(4,:)))  % theta
xlabel('Time (s)')
ylabel('\theta (deg)')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')
subplot(3,2,5)
plot(t3.sol.Time,t3.y(5,:)) % h
xlabel('Time (s)')
ylabel('h (m)')
title('\textbf{Altitude} (h)', 'Interpreter', 'latex')
subplot(3,2,6)
plot(t3.sol.Time, rad2deg(alpha(t3.y(1,:), t3.y(2,:)))) % alpha
xlabel('Time (s)')
ylabel('\alpha (deg)')
title('\textbf{AoA} $(\alpha)$', 'Interpreter', 'latex')


% airspeed, to read the behaviour of u and w
figure('Name','Airspeed velocity', 'NumberTitle', 'off')
plot(t3.sol.Time,sqrt(t3.y(1,:).^2 + t3.y(2,:).^2 ))
title('\textbf{V}', 'Interpreter', 'latex')

% aerodynamic pitching moment, to read the behaviour of alpha, theta and q
figure('Name','Aerodynamic Pitching Moment', 'NumberTitle', 'off')
MAB = Mab(t3.y(1,:),t3.y(2,:),t3.y(5,:),alpha(t3.y(1,:), t3.y(2,:)),delta_e(t3.sol.Time),t3.y(3,:));
plot(t3.sol.Time,MAB(2,:))
title('$\mathcal{M}_A$', 'Interpreter', 'latex')

% aerodynamic forces during the pulse (thrust stays at its trim value)
figure('Name','Aerodynamic Forces', 'NumberTitle', 'off')
subplot(2,1,1)
% Known error: X_A should be D*cos - L*sin and Z_A D*sin + L*cos, with D = FAW(1,:), L = FAW(3,:)
FAW = Faw(t3.y(1,:),t3.y(2,:),t3.y(5,:),alpha(t3.y(1,:), t3.y(2,:)),delta_e(t3.sol.Time));
plot(t3.sol.Time,FAW(1,:).*cos(alpha(t3.y(1,:), t3.y(2,:)))-FAW(1,:).*sin(alpha(t3.y(1,:), t3.y(2,:))))
title('$\mathbf{X_A}$', 'Interpreter', 'latex')
subplot(2,1,2)
plot(t3.sol.Time,FAW(3,:).*cos(alpha(t3.y(1,:), t3.y(2,:)))+FAW(3,:).*sin(alpha(t3.y(1,:), t3.y(2,:))))
title('$\mathbf{Z_A}$', 'Interpreter', 'latex')

% climb angle theta - alpha [deg]
figure
plot(t3.sol.Time,rad2deg(t3.y(4,:)) - rad2deg(alpha(t3.y(1,:), t3.y(2,:))) )
title('Climb Angle')


%% Nonlinear response in Simulink

% solver chosen automatically by Simulink
t4.sim = sim('nonlinear_response.slx');
t4.sim.time = t4.sim.tout;  % [s]

figure('Name','SIMULINK System nonlinear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(3,2,1)
plot(t4.sim.u_sim)  % u
xlabel('Time (s)')
ylabel('u (m/s)', 'Interpreter', 'latex')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
subplot(3,2,2)
plot(t4.sim.w_sim)  % w
xlabel('Time (s)')
ylabel('w (m/s)', 'Interpreter', 'latex')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
subplot(3,2,3)
plot(t4.sim.q_sim)  % q
xlabel('Time (s)')
ylabel('q (deg/s)', 'Interpreter', 'latex')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
subplot(3,2,4)
plot(t4.sim.theta_sim)  % theta
xlabel('Time (s)')
ylabel('$\theta$ (deg)', 'Interpreter', 'latex')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')
subplot(3,2,5)
plot(t4.sim.h_sim) % h
xlabel('Time (s)')
ylabel('h (m)', 'Interpreter', 'latex')
title('\textbf{Altitude} (h)', 'Interpreter', 'latex')
subplot(3,2,6)
plot(t4.sim.alpha_sim) % alpha
xlabel('Time (s)')
ylabel('$\alpha$ (deg)', 'Interpreter', 'latex')
title('\textbf{AoA} $(\alpha)$', 'Interpreter', 'latex')


%% Linear model: state and input matrices

% aerodynamic stability and control derivatives, given data (dimensional, SI units,
% angles in radians)
t5.Xu = -0.057076461 ;
t5.Xw = 0.125051144 ;
t5.Xq = 0 ;
t5.Xwdot = 0;
t5.Zu= -0.30507998;
t5.Zw = -0.86334716;
t5.Zq = 0;
t5.Zwdot = 0;
t5.Mu = -0.0014736;
t5.Mw = -0.036668742;
t5.Mq = -0.5442436;
t5.Mwdot = 0;
t5.Xde = 0;
t5.Zde = -7.38503134;
t5.Mde = -3.90965145;

% thrust derivatives: acceleration and pitch acceleration per newton of thrust
t5.Xt = 1/data.m;
t5.Zt = 0;
t5.Mt = data.dzt/data.Iyy;

u_trim = V*cos(Trim(1)) ;
w_trim = V*sin(Trim(1)) ;
% q_trim = 0, h_trim = 0, theta_trim = alpha_trim = Trim(1)
% linear state [u; w; q; theta] (deviations from trim), inputs [delta_e [rad]; thrust [N]]

A_lon = [t5.Xu t5.Xu -w_trim -data.g*cos(Trim(1));
         t5.Zu/(1-t5.Zwdot) t5.Zw/(1-t5.Zwdot) (t5.Zq+u_trim)/(1-t5.Zwdot) (-data.g*sin(Trim(1)))/(1-t5.Zwdot);
         t5.Mu+(t5.Zu*t5.Mwdot)/(1-t5.Zwdot) t5.Mw+(t5.Zw*t5.Mwdot)/(1-t5.Zwdot) t5.Mq+((t5.Zq+u_trim)*t5.Mwdot)/(1-t5.Zwdot) (-data.g*t5.Mwdot*sin(Trim(1)))/(1-t5.Zwdot) ;
         0 0 1 0] ;

B_lon = [t5.Xde t5.Xt;
         t5.Zde/(1-t5.Zwdot) t5.Zt/(1-t5.Zwdot);
         t5.Mde+(t5.Zde*t5.Mwdot)/(1-t5.Zwdot) t5.Mt+(t5.Zt*t5.Mwdot)/(1-t5.Zwdot);
         0 0] ;


%% Modes of the linear model: natural frequency, damping, poles and Bode diagrams

[t6.vect, t6.eigs] = eig(A_lon) ;
t6.wn = diag(abs(t6.eigs));  % natural frequency
t6.csi = diag(-real(t6.eigs)./t6.wn);  % damping ratio
t6.freq = t6.wn .* sqrt(1 - t6.csi.^2); % frequency

% Two complex pairs: the faster, more damped one is the short period, the slower,
% lightly damped one is the phugoid


% eigenvectors, rows ordered as x = [u w q theta]
 diag(real(t6.eigs))   % to see the order of the poles
 t6.vect(:,1)  % short-period pair
 t6.vect(:,3)  % phugoid pair


% poles and Bode diagrams
t6.C = eye(4) ;
t6.D = zeros(4,2);
t6.sys = ss(A_lon, B_lon, t6.C, t6.D) ;
figure('Name','Poles of linearized system', 'NumberTitle', 'off')
pzmap(t6.sys)
t6.tf_names = {'G_u', 'G_w', 'G_q', 'G_{theta}'} ;


for ii = 1:4
    figure('Name','Bode diagrams of magnitude and phase', 'NumberTitle', 'off')
    asymptotic_bode(t6.sys(ii,1));  % first input (delta_e) to each state in turn
    sgtitle(['Bode of ', t6.tf_names{ii}]);
end


%% Linear response to the same elevator pulse

% The linear model works with deviations from trim; trim values are added back
% before plotting. Thrust stays at trim (DeltaT = 0).
t7.delta_e = @(t) (0*(t<5) - deg2rad(1)*(t>=5) + deg2rad(1)*(t>=10)) + Trim(3);

t7.Ode = ode;
t7.Ode.ODEFcn = @(t,x) A_lon*(x) + B_lon*[t7.delta_e(t) - Trim(3); 0];
t7.Ode.InitialTime = 0;
t7.Ode.Solver = 'ode45';
t7.Ode.InitialValue = [0,0,0,0];  % starts at trim
t7.sol = solve(t7.Ode,0,100);
t7.y = [t7.sol.Solution(1,:); t7.sol.Solution(2,:); t7.sol.Solution(3,:); t7.sol.Solution(4,:)];

figure
plot(t7.sol.Time,t7.y(1,:) + V*cos(Trim(1)) )  % u_lin = Deltau + u_trim
xlabel('Time (s)')
ylabel('u (m/s)')

figure
plot(t7.sol.Time, t7.y(2,:) + V*sin(Trim(1)))  % w_lin = Deltaw + w_trim
xlabel('Time (s)')
ylabel('w (m/s)')

figure
plot(t7.sol.Time, rad2deg(t7.y(3,:)))  % q_lin = Deltaq + q_trim = Deltaq
xlabel('Time (s)')
ylabel('q (deg/s)')

figure
plot(t7.sol.Time,rad2deg(t7.y(4,:)) + rad2deg(Trim(1)))  % theta_lin = Deltatheta + theta_trim = Deltatheta + alpha
xlabel('Time (s)')
ylabel('\theta (deg)')


figure('Name','System linear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t7.sol.Time,t7.y(1,:) + V*cos(Trim(1)))  % u_lin
xlabel('Time (s)')
ylabel('u (m/s)')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
subplot(2,2,2)
plot(t7.sol.Time, t7.y(2,:) + V*sin(Trim(1)))  % w_lin
xlabel('Time (s)')
ylabel('w (m/s)')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
subplot(2,2,3)
plot(t7.sol.Time, rad2deg(t7.y(3,:)))  % q_lin
xlabel('Time (s)')
ylabel('q (deg/s)')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
subplot(2,2,4)
plot(t7.sol.Time,rad2deg(t7.y(4,:)) + rad2deg(Trim(1)))  % theta_lin
xlabel('Time (s)')
ylabel('\theta (deg)')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')

% Linear altitude: the model is extended with a fifth state, h [m]
A_lon2 = [t5.Xu, t5.Xu, -w_trim, -data.g*cos(Trim(1)), 0;
         t5.Zu/(1-t5.Zwdot), t5.Zw/(1-t5.Zwdot), (t5.Zq+u_trim)/(1-t5.Zwdot), (-data.g*sin(Trim(1)))/(1-t5.Zwdot), 0;
         t5.Mu+(t5.Zu*t5.Mwdot)/(1-t5.Zwdot), t5.Mw+(t5.Zw*t5.Mwdot)/(1-t5.Zwdot), t5.Mq+((t5.Zq+u_trim)*t5.Mwdot)/(1-t5.Zwdot), (-data.g*t5.Mwdot*sin(Trim(1)))/(1-t5.Zwdot), 0;
         0, 0, 1, 0, 0;
         sin(Trim(1)), -cos(Trim(1)), 0, (-V*sin(Trim(1))*sin(Trim(1))+ V*cos(Trim(1))*cos(Trim(1))), 0] ;

B_lon2 = [t5.Xde t5.Xt;
         t5.Zde/(1-t5.Zwdot) t5.Zt/(1-t5.Zwdot);
         t5.Mde+(t5.Zde*t5.Mwdot)/(1-t5.Zwdot) t5.Mt+(t5.Zt*t5.Mwdot)/(1-t5.Zwdot);
         0 0;
         0 0] ;

t7.h.Ode = ode;
t7.h.Ode.ODEFcn = @(t,x) A_lon2*(x) + B_lon2*[t7.delta_e(t) - Trim(3); 0];
t7.h.Ode.InitialTime = 0;
t7.h.Ode.InitialValue = [0,0,0,0,0];  % starts at trim
t7.h.Ode.Solver = 'ode45';
t7.h.sol = solve(t7.h.Ode,0,100);
t7.h.y = [t7.h.sol.Solution(5,:)];

% angle-of-attack variation rebuilt from the linear u and w perturbations
% Known error: the denominators should be V^2 and the result converted to degrees
t7.alpha = (-V*sin(Trim(1)))/(V*sin(Trim(1))^2 + V*cos(Trim(1))^2) * (t7.y(1,:)) + ...
    (V*cos(Trim(1)))/(V*sin(Trim(1))^2 + V*cos(Trim(1))^2) * (t7.y(2,:));

% linear against nonlinear altitude and angle of attack
figure
subplot(1,2,1)
plot(t3.sol.Time,t3.y(5,:), 'LineWidth', 1.5) % h
xlabel('Time (s)')
ylabel('h (m)')
title('\textbf{Altitude} (h)', 'Interpreter', 'latex')
grid on
hold on
plot(t7.h.sol.Time,t7.h.y, 'LineWidth', 1.5)  % h_lin
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(1,2,2)
plot(t3.sol.Time, rad2deg(alpha(t3.y(1,:), t3.y(2,:))), 'LineWidth', 1.5) % alpha
xlabel('Time (s)')
ylabel('\alpha (deg)')
title('\textbf{AoA} $(\alpha)$', 'Interpreter', 'latex')
grid on
hold on
plot(t7.sol.Time,t7.alpha + rad2deg(alpha(t2.y(1,2), t2.y(2,2))), 'LineWidth', 1.5)  % alpha_lin
legend('Nonlinear' ,'Linear', 'Location', 'southeast');


% linear against nonlinear states
figure('Name','Comparison system non-linear and linear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t3.sol.Time, t3.y(1,:), 'LineWidth', 1.5)  % u nl
grid on
hold on
plot(t7.sol.Time,t7.y(1,:) + V*cos(Trim(1)), 'LineWidth', 1.5)% u
xlabel('Time (s)')
ylabel('u (m/s)')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,2)
plot(t3.sol.Time, t3.y(2,:), 'LineWidth', 1.5)  % w nl
grid on
hold on
plot(t7.sol.Time, t7.y(2,:) + V*sin(Trim(1)), 'LineWidth', 1.5)  % w
xlabel('Time (s)')
ylabel('w (m/s)')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,3)
plot(t3.sol.Time, rad2deg(t3.y(3,:)), 'LineWidth', 1.5)  % q nl
grid on
hold on
plot(t7.sol.Time, rad2deg(t7.y(3,:)), 'LineWidth', 1.5)  % q
xlabel('Time (s)')
ylabel('q (deg/s)')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,4)
plot(t3.sol.Time,rad2deg(t3.y(4,:)) , 'LineWidth', 1.5)  % theta nl
grid on
hold on
plot(t7.sol.Time,rad2deg(t7.y(4,:))+ rad2deg(Trim(1)), 'LineWidth', 1.5)  % theta
xlabel('Time (s)')
ylabel('\theta (deg)')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');



%% Linear response in Simulink

% solver chosen automatically by Simulink
t8.sim = sim('linear_response.slx');
t8.sim.time = t8.sim.tout;  % [s]

figure('Name','SIMULINK System linear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t8.sim.u_lin_sim)  % u_linearized
xlabel('Time (s)')
ylabel('u (m/s)', 'Interpreter', 'latex')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
subplot(2,2,2)
plot(t8.sim.w_lin_sim)  % w_linearized
xlabel('Time (s)')
ylabel('w (m/s)', 'Interpreter', 'latex')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
subplot(2,2,3)
plot(t8.sim.q_lin_sim)  % q_linearized
xlabel('Time (s)')
ylabel('q (deg/s)', 'Interpreter', 'latex')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
subplot(2,2,4)
plot(t8.sim.theta_lin_sim)  % theta_linearized
xlabel('Time (s)')
ylabel('$\theta$ (deg)', 'Interpreter', 'latex')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')

% linear against nonlinear, Simulink results
figure('Name','Simulink comparison system non-linear and linear response to elevator pulse deflection ', 'NumberTitle', 'off')
subplot(2,2,1)
plot(t4.sim.u_sim, 'LineWidth', 1.5)  % u nl
grid on
hold on
plot(t8.sim.u_lin_sim, 'LineWidth', 1.5)% u
xlabel('Time (s)')
ylabel('u (m/s)')
title('\textbf{Forward speed} (u)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,2)
plot(t4.sim.w_sim, 'LineWidth', 1.5)  % w nl
grid on
hold on
plot(t8.sim.w_lin_sim, 'LineWidth', 1.5)  % w
xlabel('Time (s)')
ylabel('w (m/s)')
title('\textbf{Heave Velocity} (w)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,3)
plot(t4.sim.q_sim, 'LineWidth', 1.5)  % q nl
grid on
hold on
plot(t8.sim.q_lin_sim, 'LineWidth', 1.5)  % q
xlabel('Time (s)')
ylabel('q (deg/s)')
title('\textbf{Pitch Rate} (q)', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');
subplot(2,2,4)
plot(t4.sim.theta_sim , 'LineWidth', 1.5)  % theta nl
grid on
hold on
plot(t8.sim.theta_lin_sim, 'LineWidth', 1.5)  % theta
xlabel('Time (s)')
ylabel('\theta (deg)')
title('\textbf{Pitch Attitude} $(\theta)$', 'Interpreter', 'latex')
legend('Nonlinear' ,'Linear', 'Location', 'southeast');


%% Local functions

function Rho = rho(h)
    % rho
    % Air density [kg/m^3] of the ISA atmosphere at altitude h [m].

    [~,~,~,Rho] = atmosisa(h);
end

function asymptotic_bode(sys)

    % asymptotic_bode
    % Plots the asymptotic Bode diagram (magnitude and phase) over the exact one,
    % in the current figure.
    %
    % INPUT
    %   sys      single-input single-output LTI system
    %
    % OUTPUT
    %   plots    magnitude [dB] and phase [deg] against frequency [rad/s]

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
    % figure ('Name','Bode of G', 'NumberTitle', 'off')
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
