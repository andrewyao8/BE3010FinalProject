% Part i

% parameters for patient 1
alpha = 2; % (1/hr)
beta  = 0; % (units/(hr*g))
gamma = 0.25; % (g/(hr*units))  
eta   = 1.2; % (1/hr) 

% PI controller parameters (part e)
Kp = 5; % (1/hr)
Ki = 10; % (1/hr^2)
d = 1.05; % setpoint, midpoint of 0.8 to 1.3 (g/L)
T = 1/12;              % controller samples every 5 minutes

% create time axis with 8 hours of sleep
t = 0:T:8; % hours
N = length(t);

% intialize arrays
x = zeros(1,N); % insulin concentration
y = zeros(1,N); % glucose concentration
q = zeros(1,N); % glucose injection rate
p = zeros(1,N); % insulin injection rate
e = zeros(1,N); % error

% initial conditions
x(1) = 0.01;
y(1) = 1;
I = 0; % accumulated error 

% at t=4 hours, the pump malfunctions
p(t >= 4) = 2;

% simulate glucose concentration 
% loop through every sampling timepoint
for k = 1:N-1

    % calculate error
    e(k) = d - y(k);

    % determine how much glucose to inject depending on current error
    q(k) = max(0, Kp*e(k) + Ki*I);

    % update integral term
    I = I + e(k)*T;

    % solve the ode (assume pump rate is constant between sensor readings)
    odefun = @(time,z) [
        p(k) - alpha*z(1) + beta*z(2);
        q(k) - gamma*z(1) - eta*z(2)
    ];

    % solve for glucose and insulin concentration after 5 minutes
    [~,z] = ode45(odefun, [t(k), t(k+1)], [x(k); y(k)]);

    % update insulin and glucose concentrations
    x(k+1) = z(end,1);
    y(k+1) = z(end,2);
end

% Calculate final pump output
e(N) = d - y(N);
q(N) = max(0, Kp*e(N) + Ki*I);

% plot glucose concentration and glucose pump injection
figure('Color','w');

% glucose on left axis
yyaxis left
plot(t, y, 'b', 'LineWidth', 1.5);
hold on;

% desired glucose boundaries
yline(0.8, 'k--');
yline(1.3, 'k--');

ylabel('glucose y(t) [g/L]');
ylim([0.4 1.7]);
yticks(0.4:0.2:1.6);

% pump rate on right axis
yyaxis right
stairs(t, q, 'r', 'LineWidth', 1);

ylabel('pump q(t) [g/(L hr)]');
ylim([0 2]);
yticks(0:0.25:2);

% indicate insulin pump malfunction
xline(4, 'k:', 'Insulin pump malfunction', ...
    'LineWidth', 1.5);

% format axes
ax = gca;
ax.YAxis(1).Color = 'b';
ax.YAxis(2).Color = 'r';
ax.XColor = 'k';
ax.FontSize = 12;

xlabel('time asleep [hr]');
title('Patient 1: Insulin Pump Malfunction');

xlim([0 8]);
xticks(0:1:8);
box on;

% export figure
exportgraphics(gcf, 'Part_I.png', 'Resolution', 300);
