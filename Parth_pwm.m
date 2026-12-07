% Final Project part h (low-pass version)
% two-state pump: q = 100 g/(L*hr) (on) or q = 0 (off)
%
% the body is a low-pass filter (part b), so it only "sees" the average
% pump rate, and the on/off ripple gets filtered out more when the pulses
% are faster. so instead of big pulses every ~12 min we:
%   1. use the PI controller from part f to pick an average rate q_PI
%      at every 5 min reading
%   2. turn that into on-time: tau = q_PI*Ts/100, so the average over
%      5 min is exactly q_PI
%   3. split tau into m = 5 short pulses, one every minute
% glucose swing is about (average rate)*(time between pulses), so
% 1 min pulses give a swing of about 1.26 * (1/60) = 0.02 g/L

% from problem statement
alpha = [2,1,0.7,0.9]; % (1/hr)
beta = [0.00,0.01,0.00,0.00]; % (units/(hr*g))
gamma = [0.25,0.15,0.22,0.2]; % (g/(hr*units))
eta = [1.2,0.8,1.1,1.5]; % (1/hr)

% controller from part f
d    = 1.05;    % setpoint (g/L)
Kp   = 5;       % (1/hr)
Ki   = 10;      % (1/hr^2)
Ts   = 5/60;    % sensor reads every 5 min (hr)

% pump
q_on = 100;     % pump rate when on (g/(L*hr)), also the max average rate
m    = 5;       % pulses per 5 min reading (one every minute)

% 8 hours of sleep with a 0.1 second time step
% (pulses are under 1 s long, so 1 s steps are too coarse here)
T  = 8;
dt = 0.1/3600;
N  = round(T/dt);
t  = (0:N) * dt;

Y    = zeros(4, N+1);   % glucose for each patient
Qavg = zeros(4, N+1);   % average pump rate q_PI for each patient
Q    = zeros(4, N+1);   % actual on/off pump output for each patient

% loop through every patient
for i = 1:4

  % initial conditions x(0) = 0.01 U/L, y(0) = 1 g/L
  x = zeros(1, N+1);  y = zeros(1, N+1);
  x(1) = 0.01;
  y(1) = 1;

  I = 0;          % accumulated error
  qpi = 0;        % average pump rate from the PI controller
  tau = 0;        % total on-time per 5 min (hr)
  t_read = 0;     % time of the last sensor reading
  next_read = 0;  % time of next sensor reading

  for k = 1:N

    % new sensor reading every 5 min, update the PI rate
    if t(k) >= next_read - 1e-9
      e = d - y(k);   % positive error means glucose is too low

      % don't add to the integral if the pump is saturated
      % (q = 0 with negative error or q = q_on with positive error)
      v = Kp*e + Ki*(I + e*Ts);
      pump_off_and_falling  = (v < 0)    && (e < 0);
      pump_maxed_and_rising = (v > q_on) && (e > 0);
      if ~pump_off_and_falling && ~pump_maxed_and_rising
        I = I + e*Ts;
      end

      qpi = Kp*e + Ki*I;
      qpi = min(max(qpi, 0), q_on);   % average rate has to be between 0 and 100
      tau = qpi*Ts/q_on;              % on-time so that 100*tau/Ts = qpi
      t_read = t(k);
      next_read = next_read + Ts;
    end

    % time since the start of the current 1 min slot
    % (the 5 min are split into m slots, each starts with a pulse of tau/m)
    slot = Ts/m;
    t_in_slot = mod(t(k) - t_read + 1e-9, slot);
    if t_in_slot < tau/m
      u = q_on;   % pump on
    else
      u = 0;      % pump off
    end
    Q(i, k) = u;
    Qavg(i, k) = qpi;

    % RK4 step for dx/dt and dy/dt
    f = @(xx, yy) [-alpha(i)*xx + beta(i)*yy;  u - gamma(i)*xx - eta(i)*yy];
    k1 = f(x(k),             y(k));
    k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
    k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
    k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
    x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
    y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
  end
  Q(i, end) = Q(i, end-1);
  Qavg(i, end) = Qavg(i, end-1);
  Y(i, :) = y;

  % numbers for the report
  late = y(t > 2);   % after glucose has settled
  fprintf('Patient %d: lowest %.3f, highest %.3f, after 2 hr %.3f to %.3f (swing %.3f)\n', ...
          i, min(y), max(y), min(late), max(late), max(late) - min(late));
end

% figure 1: whole night, pump shown as its 5 min average (q_PI)
% (the real pump is a 100 g/(L hr) pulse every minute, too thin to see over 8 hr)
figure;
for i = 1:4
  subplot(2, 2, i);
  [ax, h1, h2] = plotyy(t, Y(i, :), t, Qavg(i, :));
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 1);
  hold(ax(1), 'on');

  % we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');

  set(ax(1), 'YLim', [0.4 1.7], 'YTickMode', 'auto', 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(Qavg(i, :))], 'YTickMode', 'auto', 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'avg pump rate [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), sprintf('Patient %d', i));
  grid(ax(1), 'on');
end

% figure 2: 15 min zoom on patient 1 to show the actual on/off pulses
figure;
z = (t >= 4) & (t <= 4 + 15/60);
[ax, h1, h2] = plotyy(60*(t(z) - 4), Y(1, z), 60*(t(z) - 4), Q(1, z));
set(h1, 'Color', 'b', 'LineWidth', 1.5);
set(h2, 'Color', 'r', 'LineWidth', 1);
set(ax(2), 'YLim', [0 115], 'YTickMode', 'auto', 'YColor', 'r');
set(ax(1), 'YTickMode', 'auto', 'YColor', 'b');
ylabel(ax(1), 'glucose y(t) [g/L]');
ylabel(ax(2), 'pump q(t) [g/(L hr)]');
xlabel(ax(1), 'minutes after hour 4');
title(ax(1), 'Patient 1, 15 min zoom: one pulse every minute');
grid(ax(1), 'on');
