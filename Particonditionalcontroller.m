% Part i

% parameters for patient 1
alpha = 2; % (1/hr)
beta  = 0; % (units/(hr*g))
gamma = 0.25; % (g/(hr*units))  
eta   = 1.2; % (1/hr) 

% PI controller parameters
Kp = 5; % (1/hr)
Ki = 10; % (1/hr^2)
d = 1.05; % setpoint, midpoint of 0.8 to 1.3 (g/L)
T = 1/12; % controller samples every 5 minutes
qmax = 20; % maximum glucose pump rate (g/(L*hr))

% create time axis with 8 hours of sleep
t = 0:T:8; % hours
N = length(t);

% initialize arrays
x = zeros(1,N); % insulin concentration
y = zeros(1,N); % glucose concentration
q = zeros(1,N); % glucose injection rate
p = zeros(1,N); % insulin injection rate
e = zeros(1,N); % error

% initial conditions
x(1) = 0.01;
y(1) = 1;
I = 0; % accumulated error 

% at t=4 hours, the insulin pump malfunctions
p(t >= 4) = 2;

% simulate glucose concentration 
% loop through every sampling timepoint
for k = 1:N-1

    % calculate error
    e(k) = d - y(k);

    % calculate hypothetical pump output if integral is updated
    v = Kp*e(k) + Ki*(I + e(k)*T);

    % check whether integration would worsen pump saturation
    pump_off_and_falling = (v < 0) && (e(k) < 0);
    pump_maxed_and_rising = (v > qmax) && (e(k) > 0);

    % only update integral if neither condition is satisfied
    if ~pump_off_and_falling && ~pump_maxed_and_rising
        I = I + e(k)*T;
    end

    % calculate actual PI controller output
    q(k) = Kp*e(k) + Ki*I;

    % constrain pump output between 0 and qmax
    q(k) = min(max(q(k), 0), qmax);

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

% hold final pump output, consistent with part g
e(N) = d - y(N);
q(N) = q(N-1);

% plot glucose concentration, glucose injection, and insulin injection
figure('Color','w');

% glucose concentration on left axis
yyaxis left
h1 = plot(t, y, 'b', 'LineWidth', 1.5);
hold on;

% desired glucose boundaries
yline(0.8, 'k--');
yline(1.3, 'k--');

ylabel('Glucose y(t) [g/L]');
ylim([0.4 1.7]);
yticks(0.4:0.2:1.6);

% glucose and insulin injection rates on right axis
yyaxis right
h2 = stairs(t, q, 'r', 'LineWidth', 1.5);
hold on;
h3 = stairs(t, p, 'g', 'LineWidth', 1.5);

ylabel('Injection rate [glucose: g/(L hr), insulin: U/(L hr)]');
ylim([0 1.15*max([q p])]);

% indicate insulin pump malfunction
xline(4, 'k:', 'Insulin pump malfunction', ...
    'LineWidth', 1.5);

% format axes
ax = gca;
ax.YAxis(1).Color = 'b';
ax.YAxis(2).Color = 'k';
ax.XColor = 'k';
ax.FontSize = 12;

xlabel('Time asleep [hr]');
title('Patient 1: Insulin Pump Malfunction');

legend([h1 h2 h3], ...
    {'Glucose concentration', ...
     'Glucose injection rate', ...
     'Insulin injection rate'}, ...
    'Location', 'best');

xlim([0 8]);
xticks(0:1:8);
box on;

% export figure
exportgraphics(gcf, 'Part_I.png', 'Resolution', 300);

