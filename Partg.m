% Final Project part g
% four unknown patients from the TAs, same controller as part f
% (PI with the integral stopping when the pump is saturated)
% type the TAs' numbers into the table below and run

% one row per patient: alpha (1/hr), beta (units/(hr*g)), gamma (g/(hr*units)), eta (1/hr)
P = [ 2.0  0.00  0.25  1.2      % <- replace with the TAs' patients
      1.0  0.01  0.15  0.8
      0.7  0.00  0.22  1.1
      0.9  0.00  0.20  1.5 ];
npat = size(P, 1);

% controller from part f
d    = 1.05;    % setpoint (g/L)
Kp   = 5;       % (1/hr)
Ki   = 10;      % (1/hr^2)
Ts   = 5/60;    % sensor reads every 5 min (hr)
qmax = 20;      % max pump rate (g/(L*hr))

% 8 hours of sleep with a 1 second time step
T  = 8;
dt = 1/3600;
N  = round(T/dt);
t  = (0:N) * dt;

Y = zeros(npat, N+1);   % glucose for each patient
Q = zeros(npat, N+1);   % pump rate for each patient

% loop through every patient
for r = 1:npat
  alpha = P(r, 1);  beta = P(r, 2);  gamma = P(r, 3);  eta = P(r, 4);

  x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);
  x(1) = 0.01;    % (U/L)
  y(1) = 1;       % (g/L)

  I = 0;          % accumulated error
  u = 0;          % pump rate
  next_read = 0;  % time of next sensor reading

  for k = 1:N

    % new sensor reading every 5 min, update pump rate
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

    % RK4 step for dx/dt and dy/dt
    f = @(xx, yy) [-alpha*xx + beta*yy;  u - gamma*xx - eta*yy];
    k1 = f(x(k),              y(k));
    k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
    k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
    k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
    x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
    y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
  end
  q(end) = q(end-1);

  Y(r, :) = y;
  Q(r, :) = q;

  % numbers for the demo
  in_range = all(y >= 0.8 & y <= 1.3);
  fprintf('patient %d: glucose %.3f to %.3f g/L, in 0.8-1.3 all night = %d\n', ...
          r, min(y), max(y), in_range);
end

figure;

% glucose on left axis, pump rate on right axis
for r = 1:npat
  subplot(2, 2, r);
  [ax, h1, h2] = plotyy(t, Y(r, :), t, Q(r, :));
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 1);
  hold(ax(1), 'on');
  % we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');
  set(ax(1), 'YLim', [0.4 1.7], 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(Q(r, :))], 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), sprintf('unknown patient %d', r));
  grid(ax(1), 'on');
end
