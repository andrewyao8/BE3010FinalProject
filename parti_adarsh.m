% Final Project part i
% insulin pump malfunction for patient 1: at t = 4 hr the insulin pump
% turns on at p = 2 U/(L*hr) and stays on for the rest of the night
% glucose pump uses the controller from part f
% (PI with the integral stopping when the pump is saturated)

% patient 1 from problem statement
alpha = 2;      % (1/hr)
beta = 0.00;    % (units/(hr*g))
gamma = 0.25;   % (g/(hr*units))
eta = 1.2;      % (1/hr)

% controller from part f
d    = 1.05;    % setpoint (g/L)
Kp   = 5;       % (1/hr)
Ki   = 10;      % (1/hr^2)
Ts   = 5/60;    % sensor reads every 5 min (hr)
qmax = 20;      % max pump rate (g/(L*hr))

% insulin pump malfunction
t_fail = 4;     % time the insulin pump turns on (hr)
p_fail = 2;     % insulin rate after it turns on (U/(L*hr))

% 8 hours of sleep with a 1 second time step
T  = 8;
dt = 1/3600;
N  = round(T/dt);
t  = (0:N) * dt;

% initial conditions x(0) = 0.01 U/L, y(0) = 1 g/L
x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);  p = zeros(1, N+1);
x(1) = 0.01;
y(1) = 1;

I = 0;          % accumulated error
u = 0;          % glucose pump rate
next_read = 0;  % time of next sensor reading

for k = 1:N

  % insulin pump is off until it malfunctions at t = 4 hr
  if t(k) >= t_fail - 1e-9
    pin = p_fail;
  else
    pin = 0;
  end
  p(k) = pin;

  % new sensor reading every 5 min, update glucose pump rate
  if t(k) >= next_read - 1e-9
    e = d - y(k);   % positive error means glucose is too low

    % don't add to the integral if the pump is saturated
    % (q = 0 with negative error or q = qmax with positive error)
    v = Kp*e + Ki*(I + e*Ts);
    pump_off_and_falling  = (v < 0)    && (e < 0);
    pump_maxed_and_rising = (v > qmax) && (e > 0);
    if ~pump_off_and_falling && ~pump_maxed_and_rising
      I = I + e*Ts;
    end

    u = Kp*e + Ki*I;
    u = min(max(u, 0), qmax);   % q_new = max(0, q_PI), capped at qmax
    next_read = next_read + Ts;
  end
  q(k) = u;   % pump rate held constant between readings

  % RK4 step for dx/dt and dy/dt (insulin p now enters dx/dt)
  f = @(xx, yy) [pin - alpha*xx + beta*yy;  u - gamma*xx - eta*yy];
  k1 = f(x(k),              y(k));
  k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
  k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
  k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
  x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
  y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
end
q(end) = q(end-1);
p(end) = p(end-1);

% numbers for the report
after = t >= t_fail;
fprintf('lowest glucose %.3f g/L, lowest after malfunction %.3f g/L, final glucose %.3f g/L\n', ...
        min(y), min(y(after)), y(end));
fprintf('glucose pump rate before malfunction %.3f, at end of night %.3f g/(L hr)\n', ...
        q(find(after, 1) - 1), q(end));

figure;

% glucose on left axis, pump rates on right axis
[ax, h1, h2] = plotyy(t, y, t, q);
set(h1, 'Color', 'b', 'LineWidth', 1.5);
set(h2, 'Color', 'r', 'LineWidth', 1);
hold(ax(1), 'on');
hold(ax(2), 'on');
h3 = plot(ax(2), t, p, 'g', 'LineWidth', 1);   % insulin pump rate

% we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
plot(ax(1), [0 T], [0.8 0.8], 'k--');
plot(ax(1), [0 T], [1.3 1.3], 'k--');

% dotted line where the insulin pump malfunctions
plot(ax(1), [t_fail t_fail], [0.4 1.7], 'k:', 'LineWidth', 1.5);
text(ax(1), t_fail + 0.1, 1.6, 'insulin pump malfunction');

set(ax(1), 'YLim', [0.4 1.7], 'YTickMode', 'auto', 'YColor', 'b', 'XLim', [0 T]);
set(ax(2), 'YLim', [0 1.15*max([q p])], 'YTickMode', 'auto', 'YColor', 'k', 'XLim', [0 T]);
ylabel(ax(1), 'glucose y(t) [g/L]');
ylabel(ax(2), 'pump rate [glucose g/(L hr), insulin U/(L hr)]');
xlabel(ax(1), 'time asleep [hr]');
title(ax(1), 'Patient 1: insulin pump malfunction');
legend([h1 h2 h3], {'glucose y(t)', 'glucose pump q(t)', 'insulin pump p(t)'}, 'Location', 'southwest');
grid(ax(1), 'on');
