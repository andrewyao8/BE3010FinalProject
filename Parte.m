% Part (e): PI controller for the four NIH patients
% BE 3010 final
%
% The model (with no insulin input, p = 0):
%   dx/dt = -alpha*x + beta*y          (insulin)
%   dy/dt = q - gamma*x - eta*y        (glucose)
% The controller reads glucose y, compares it to the setpoint d, and sets the
% glucose pump rate q:
%   e = d - y
%   q = Kp*e + Ki*(integral of e)      (PI controller)

% patient parameters (alpha and eta in 1/hr, beta and gamma from the model)
alpha = [2    1    0.7  0.9 ];
beta  = [0.00 0.01 0.00 0.00];
gamma = [0.25 0.15 0.22 0.20];
eta   = [1.2  0.8  1.1  1.5 ];

% controller settings
d    = 1.05;    % setpoint [g/L], middle of the 0.8 to 1.3 g/L range
Kp   = 5;       % proportional gain [1/hr]
Ki   = 10;      % integral gain [1/hr^2]
Ts   = 5/60;    % the sensor reads glucose every 5 minutes (in hours)
qmax = 20;      % the pump can't go above 20 g/(L hr), and can't go below 0

% simulation settings
T  = 8;         % 8 hours of sleep
dt = 1/3600;    % 1 second time step (in hours)
N  = round(T/dt);
t  = (0:N) * dt;

figure;

for i = 1:4

  % starting values: x(0) = 0.01 U/L, y(0) = 1 g/L
  x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);
  x(1) = 0.01;
  y(1) = 1;

  I = 0;          % running integral of the error
  u = 0;          % pump rate the controller picked at the last reading
  next_read = 0;  % time of the next sensor reading

  for k = 1:N

    % every 5 minutes the sensor reads glucose and the controller updates q
    if t(k) >= next_read - 1e-9
      e = d - y(k);                       % error: positive means glucose is too low

      % anti-windup: if the pump is already maxed out (or off) and the error
      % would push it further that way, stop adding to the integral, otherwise
      % the integral keeps growing and the pump stays on/off too long later
      v = Kp*e + Ki*(I + e*Ts);
      saturated = (v > qmax && e > 0) || (v < 0 && e < 0);
      if ~saturated
        I = I + e*Ts;                     % add this reading's error to the integral
      end

      u = Kp*e + Ki*I;                    % PI law
      u = min(max(u, 0), qmax);           % the pump can only add glucose, up to qmax
      next_read = next_read + Ts;
    end
    q(k) = u;                             % pump holds this rate until the next reading

    % move the model forward one time step with RK4 (more accurate than Euler)
    % f gives [dx/dt; dy/dt] for a given x, y
    f = @(xx, yy) [-alpha(i)*xx + beta(i)*yy;  u - gamma(i)*xx - eta(i)*yy];
    k1 = f(x(k),             y(k));
    k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
    k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
    k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
    x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
    y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
  end
  q(end) = q(end-1);

  % print numbers we use in report
  fprintf('Patient %d: lowest glucose %.3f, highest %.3f, final pump rate %.2f g/(L hr)\n', ...
          i, min(y), max(y), q(end));

  % plot glucose (left axis, blue) and pump rate (right axis, red) together
  subplot(2, 2, i);
  [ax, h1, h2] = plotyy(t, y, t, q);
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 1);
  hold(ax(1), 'on');

  % dashed lines for the target range 0.8 to 1.3 g/L
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');

  % same glucose axis for every patient so they can be compared
  set(ax(1), 'YLim', [0.4 1.7], 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(q)], 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), sprintf('Patient %d', i));
  grid(ax(1), 'on');
end
