% Final Project part h
% two-state pump: q = 100 g/(L*hr) (on) or q = 0 (off)
%
% hysteresis controller, checked at every 5 min sensor reading:
%   y > 1.175           -> pump off
%   y < 0.925           -> pump on for a short pulse of length tau
%   0.925 <= y <= 1.175 -> keep the previous state
%
% the pump can't stay on for 5 min between readings, since at
% 100 g/(L*hr) glucose would rise by about 8 g/L before the next reading.
% we pick tau so one pulse adds about 0.25 g/L (goes from 0.925 to 1.175):
%   100 g/(L*hr) * tau = 0.25 g/L  ->  tau = 0.0025 hr = 9 s

% from problem statement
alpha = [2,1,0.7,0.9]; % (1/hr)
beta = [0.00,0.01,0.00,0.00]; % (units/(hr*g))
gamma = [0.25,0.15,0.22,0.2]; % (g/(hr*units))
eta = [1.2,0.8,1.1,1.5]; % (1/hr)

% pump and controller
q_on  = 100;      % pump rate when on (g/(L*hr))
y_low = 0.925;    % turn pump on below this (g/L)
y_high = 1.175;   % turn pump off above this (g/L)
tau   = 9/3600;   % length of one pump pulse, 9 s (hr)
Ts    = 5/60;     % sensor reads every 5 min (hr)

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

  pulse_end = -1;   % time the current pulse ends (no pulse at the start)
  next_read = 0;    % time of next sensor reading
  n_pulses  = 0;    % count pulses for report

  for k = 1:N

    % new sensor reading every 5 min, decide what the pump does
    if t(k) >= next_read - 1e-9
      if y(k) < y_low
        pulse_end = t(k) + tau;   % glucose too low: start a pulse
        n_pulses = n_pulses + 1;
      elseif y(k) > y_high
        pulse_end = -1;           % glucose too high: pump off
      end
      % in between 0.925 and 1.175: nothing changes
      next_read = next_read + Ts;
    end

    % pump is on only during a pulse
    if t(k) < pulse_end - 1e-9
      u = q_on;
    else
      u = 0;
    end
    q(k) = u;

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

  % numbers for report
  fprintf('Patient %d: lowest glucose %.3f, highest %.3f, %d pulses overnight\n', ...
          i, min(y), max(y), n_pulses);

  % glucose on left axis, pump rate on right axis
  subplot(2, 2, i);
  [ax, h1, h2] = plotyy(t, y, t, q);
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 0.5);
  hold(ax(1), 'on');

  % draw the glucose axis on top so the pump pulses don't cover it
  axes(ax(1));
  set(ax(1), 'Color', 'none');
  set(ax(2), 'Color', 'w');

  % we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');

  % dotted lines for the on/off thresholds 0.925 and 1.175 g/L
  plot(ax(1), [0 T], [y_low y_low], 'k:');
  plot(ax(1), [0 T], [y_high y_high], 'k:');

  % same glucose axis for every patient
  set(ax(1), 'YLim', [0.4 1.7], 'YTickMode', 'auto', 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 115], 'YTickMode', 'auto', 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), sprintf('Patient %d', i));
  grid(ax(1), 'on');
end
