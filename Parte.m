% Final Project part e
% PI controller: e = d - y, q = Kp*e + Ki*(integral of e)

% from problem statement
alpha = [2,1,0.7,0.9]; % (1/hr)
beta = [0.00,0.01,0.00,0.00]; % (units/(hr*g))
gamma = [0.25,0.15,0.22,0.2]; % (g/(hr*units))
eta = [1.2,0.8,1.1,1.5]; % (1/hr)

% controller
d    = 1.05;    % setpoint, midpoint of 0.8 to 1.3 (g/L)
Kp   = 5;       % (1/hr)
Ki   = 10;      % (1/hr^2)
Ts   = 5/60;    % sensor reads every 5 min (hr)

% 8 hours of sleep with a 1 second time step
T  = 8;
dt = 1/3600;
N  = round(T/dt);
t  = (0:N) * dt;

figure;

% loop through every patient
for i = 1:4

  % initial conditions x(0) = 0.01 U/L, y(0) = 1 g/L
  x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);
  x(1) = 0.01;
  y(1) = 1;

  I = 0;          % accumulated error
  u = 0;          % pump rate
  next_read = 0;  % time of next sensor reading

  for k = 1:N

    % new sensor reading every 5 min, update pump rate
    if t(k) >= next_read - 1e-9
      e = d - y(k);   % positive error means glucose is too low
      I = I + e*Ts;   % add this reading's error to the integral
      u = Kp*e + Ki*I;
      next_read = next_read + Ts;
    end
    q(k) = u;   % pump rate held constant between readings

    % RK4 step for dx/dt and dy/dt
    f = @(xx, yy) [-alpha(i)*xx + beta(i)*yy;  u - gamma(i)*xx - eta(i)*yy];
    k1 = f(x(k),             y(k));
    k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
    k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
    k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
    x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
    y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
  end
  q(end) = q(end-1);

  % numbers for the report
  fprintf('Patient %d: lowest glucose %.3f, highest %.3f, final pump rate %.2f g/(L hr)\n', ...
          i, min(y), max(y), q(end));

  % glucose on left axis, pump rate on right axis
  subplot(2, 2, i);
  [ax, h1, h2] = plotyy(t, y, t, q);
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 1);
  hold(ax(1), 'on');

  % we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');

  % same glucose axis for every patient
  set(ax(1), 'YLim', [0.4 1.7], 'YTickMode', 'auto', 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(q)], 'YTickMode', 'auto', 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), sprintf('Patient %d', i));
  grid(ax(1), 'on');
end
