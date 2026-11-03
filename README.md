https://drive.google.com/file/d/1LWigu8DhhNQIzFb5FW6Zl6Yl4smgiRGA/view?usp=drivesdk


https://drive.google.com/drive/folders/1ybvDetHXsfnww73jNzVstQqkH0DFT5WV



%% IMPROVED 3D BOUNCING BALL MODEL (BBM)
% Based on Lu and Yue (2026), Section II
% DOI: 10.2514/1.G009351
%
% Tank rotational excitation validation
% Units: SI

clear; clc; close all;

%% 1. TANK PARAMETERS FROM THE PAPER

p.R = 1.675;          % Tank radius (m)
p.H = 3.85/2;         % Half cylindrical length (m)
p.g = 1.6;             % Gravity (m/s^2)
p.gravity = [-p.g;0;0]; % XT points opposite to gravity

p.Tend = 30;           % Simulation time (s)
p.dt = 0.05;           % Maximum integration step (s)

% Tank position relative to tank reference point
p.rT = [0;0;0];

%% 2. BBM PARAMETERS
% IMPORTANT:
% These numerical values are NOT supplied in the paper.
% Enter calibrated values before running the simulation.

p.r0 = NaN;       % Equivalent spherical shell radius (m)
p.mB = NaN;       % Concentrated sloshing mass (kg)
p.kb = NaN;       % Linear stiffness (N/m)
p.alpha = NaN;    % Nonlinear coefficient (1/m)
p.cv = NaN;       % Damping coefficient (kg/s)
p.ftau = NaN;     % Tangential friction coefficient (kg/s)

% Initial particle position and velocity.
% Initial position corresponds to a shell just touching
% the lower curved tank boundary.
% Modify if using a different initial liquid configuration.

if any(isnan([p.r0,p.mB,p.kb,p.alpha,p.cv,p.ftau]))
    error(['Enter calibrated BBM parameters: r0, mB, kb, ', ...
           'alpha, cv and ftau before running.']);
end

p.rB0 = [-p.H-p.R+p.r0; 0; 0];
p.vB0 = [0;0;0];

%% 3. INITIAL CONDITIONS

% State vector:
% X = [rBx rBy rBz vBx vBy vBz]'

X0 = [p.rB0; p.vB0];

%% 4. NUMERICAL SOLUTION

options = odeset('RelTol',1e-7, ...
                 'AbsTol',1e-9, ...
                 'MaxStep',p.dt);

[t,X] = ode15s(@(t,X) bbmODE(t,X,p), ...
               [0 p.Tend],X0,options);

%% 5. POST-PROCESSING

N = length(t);

position = X(:,1:3);
velocity = X(:,4:6);

FL = zeros(N,3);
Fn = zeros(N,3);
Ftau = zeros(N,3);
TL = zeros(N,3);
compression = zeros(N,1);
omegaHistory = zeros(N,3);

for i = 1:N

    [alphaTank,omega] = tankMotion(t(i));

    [Fn_i,Ftau_i,s,n] = contactForce( ...
        position(i,:)',velocity(i,:)',p);

    FL_i = Fn_i + Ftau_i;

    % Equation (19): sloshing torque
    if s > 0
        momentArm = p.rT + position(i,:)' ...
                    + (p.r0-s)*n;

        TL_i = cross(momentArm,FL_i);
    else
        TL_i = zeros(3,1);
    end

    FL(i,:) = FL_i';
    Fn(i,:) = Fn_i';
    Ftau(i,:) = Ftau_i';
    TL(i,:) = TL_i';
    compression(i) = s;
    omegaHistory(i,:) = omega';
end

%% 6. PLOTS

figure;

plot(t,position(:,1),'LineWidth',1.5);
hold on;
plot(t,position(:,2),'LineWidth',1.5);
plot(t,position(:,3),'LineWidth',1.5);

xlabel('Time (s)');
ylabel('Position (m)');
title('BBM Liquid Particle Position');
legend('X','Y','Z');
grid on;

figure;

plot(t,vecnorm(FL,2,2),'LineWidth',1.5);
xlabel('Time (s)');
ylabel('Sloshing Force (N)');
title('Total Sloshing Force');
grid on;

figure;

plot(t,TL(:,1),'LineWidth',1.5);
hold on;
plot(t,TL(:,2),'LineWidth',1.5);
plot(t,TL(:,3),'LineWidth',1.5);

xlabel('Time (s)');
ylabel('Torque (Nm)');
title('Sloshing Torque');
legend('T_x','T_y','T_z');
grid on;

figure;

plot(t,compression,'LineWidth',1.5);
xlabel('Time (s)');
ylabel('Spring Compression (m)');
title('Tank Wall Contact and Spring Compression');
grid on;

figure;

plot3(position(:,1),position(:,2),position(:,3), ...
      'LineWidth',1.5);

xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
title('3D Liquid Particle Trajectory');
grid on;
axis equal;

%% 7. DISPLAY RESULTS

fprintf('Maximum spring compression: %.6f m\n', ...
        max(compression));

fprintf('Maximum sloshing force: %.6f N\n', ...
        max(vecnorm(FL,2,2)));

fprintf('Maximum sloshing torque: %.6f Nm\n', ...
        max(vecnorm(TL,2,2)));

%% LOCAL FUNCTIONS

function dX = bbmODE(t,X,p)

    rB = X(1:3);
    vB = X(4:6);

    [alphaTank,omega] = tankMotion(t);

    [Fn,Ftau,~,~] = contactForce(rB,vB,p);

    FL = Fn + Ftau;

    % Equation (4), with zero tank-centre translational acceleration
    aB = -FL/p.mB + p.gravity ...
         - cross(alphaTank,rB) ...
         - cross(omega,cross(omega,rB)) ...
         - 2*cross(omega,vB);

    dX = [vB;aB];

end

function [Fn,Ftau,s,n] = contactForce(rB,vB,p)

    x = rB(1);
    y = rB(2);
    z = rB(3);

    %% Cassini geometry: Equation (13)

    if x < -p.H

        % Left curved section
        qvec = [x+p.H;y;z];
        q = norm(qvec);

    elseif x <= p.H

        % Cylindrical section
        qvec = [0;y;z];
        q = norm(qvec);

    else

        % Right curved section
        qvec = [x-p.H;y;z];
        q = norm(qvec);

    end

    %% Equation (15): spring compression

    s = q + p.r0 - p.R;

    Fn = zeros(3,1);
    Ftau = zeros(3,1);
    n = zeros(3,1);

    %% Contact condition

    if s > 0

        if q < 1e-12
            error('Undefined contact normal: q is zero.');
        end

        n = qvec/q;

        vn = dot(vB,n);

        %% Equation (16): nonlinear normal force

        if p.r0-s <= 0
            error('Invalid compression: r0-s must be positive.');
        end

        stiffness = p.kb*(1 + ...
            p.alpha*s^2/(p.r0-s));

        Fn = (stiffness*s + p.cv*vn)*n;

        %% Equation (17): tangential friction

        vTangential = vB - vn*n;

        Ftau = p.ftau*vTangential;

    end

end

function [alphaTank,omega] = tankMotion(t)

    % Bang-bang angular acceleration:
    % alphaZ = +0.05 during 0-2 seconds
    % alphaZ = -0.05 during 10-12 seconds

    aZ = 0;

    if t >= 0 && t <= 2
        aZ = 0.05;

    elseif t >= 10 && t <= 12
        aZ = -0.05;
    end

    % Analytical integration of angular acceleration

    if t <= 0
        wZ = 0;

    elseif t <= 2
        wZ = 0.05*t;

    elseif t <= 10
        wZ = 0.1;

    elseif t <= 12
        wZ = 0.1 - 0.05*(t-10);

    else
        wZ = 0;
    end

    alphaTank = [0;0;aZ];
    omega = [0;0;wZ];

end
