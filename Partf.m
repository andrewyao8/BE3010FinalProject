% Part (f): random starting glucose, patient 1
% BE 3010 final
%
% Glucose at bedtime, y(0), can be anywhere from 0.5 to 1.6 g/L.
% We use the PI controller from Part (e). The pump can't remove glucose, so
%     q_new = max(0, q_PI),    q_PI = Kp*e + Ki*(integral of e)
%
% If glucose starts above the setpoint, the error is negative and the
% integral keeps decreasing even though the pump is already off (q = 0).
% When glucose drops below the setpoint, that built-up negative error keeps
% the pump off too long and glucose falls too low.
%
% We compare three ways of handling the integral:
%   rule 0: original, always add the error to the integral
%   rule 1: set the integral to 0 whenever y > 1.05
%   rule 2: stop adding to the integral only while the pump is saturated
%           (q = 0 with negative error, or q = qmax with positive error)
%
% Rule 1 fixes the low point at the start of the night, but later, when
% glucose sits at 1.05 and rises even slightly above it, the integral is
% erased. The integral is what holds the pump at the rate the body needs
% (about 1.26 g/(L hr) for patient 1), so the pump briefly stops and glucose
% drops. Rule 2 only pauses the integral when the pump is stuck at a limit,
% so it never erases that stored rate.
%
% The model (no insulin input, p = 0):
%   dx/dt = -alpha*x + beta*y          (insulin)
%   dy/dt = q - gamma*x - eta*y        (glucose)
%
% Output: the numbers we quote in Part (f) of the report, and the 4-panel
% figure (60 random starts with rule 2, plus one example night for each rule).

% patient 1 parameters
alpha = 2;      % [1/hr]
beta  = 0.00;   % [U/(hr g)]
gamma = 0.25;   % [g/(hr U)]
eta   = 1.2;    % [1/hr]

% controller settings (same as Part e)
d    = 1.05;    % setpoint [g/L]
Kp   = 5;       % proportional gain [1/hr]: pump rate per g/L of error
Ki   = 10;      % integral gain [1/hr^2]: pump rate per (g/L * hr) of built-up error
Ts   = 5/60;    % sensor reads glucose every 5 minutes [hr]
qmax = 20;      % max pump rate [g/(L hr)]

% time
T  = 8;         % 8 hours of sleep
dt = 1/3600;    % 1 second step [hr]
N  = round(T/dt);
t  = (0:N) * dt;

% 60 random starting glucose values between 0.5 and 1.6 g/L
% rand gives numbers from 0 to 1, so 0.5 + 1.1*rand gives 0.5 to 1.6
rand('seed', 26);                       % fixed seed: same random numbers every time we run
y0_random = 0.5 + 1.1*rand(1, 60);

% list of every run: starting glucose and which rule to use
% (rules 1 and 2 use the SAME 60 starting values so we can compare them fairly)
%   runs 1-60:    random y(0), rule 1
%   runs 61-120:  same random y(0), rule 2
%   run 121:      y(0) = 1.6, rule 0   (for the figure)
%   run 122:      y(0) = 0.5, rule 1   (for the figure)
%   run 123:      y(0) = 0.5, rule 2   (for the figure)
y0_list   = [y0_random,   y0_random,     1.6, 0.5, 0.5];
rule_list = [ones(1, 60), 2*ones(1, 60), 0,   1,   2  ];
nruns = length(y0_list);

Y = zeros(nruns, N+1);                  % glucose, one row per run
Q = zeros(nruns, N+1);                  % pump rate, one row per run

for r = 1:nruns
  rule = rule_list(r);

  x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);
  x(1) = 0.01;                          % starting insulin [U/L]
  y(1) = y0_list(r);                    % starting glucose [g/L]

  I = 0;          % integral of the error, built up one reading at a time
  u = 0;          % current pump rate
  next_read = 0;  % time of the next sensor reading [hr]

  for k = 1:N

    % sensor reading every 5 minutes: update the pump rate
    if t(k) >= next_read - 1e-9
      e = d - y(k);                     % positive error = glucose too low

      % the integral is a running sum: each reading adds e*Ts
      % (the area of one rectangle under the error curve)

      if rule == 0
        I = I + e*Ts;                   % always add the error

      elseif rule == 1
        if y(k) > d
          I = 0;                        % glucose above setpoint: integral = 0
        else
          I = I + e*Ts;
        end

      elseif rule == 2
        % first check what the pump rate WOULD be if we added this error
        v = Kp*e + Ki*(I + e*Ts);
        % the pump is saturated if it would go below 0 while the error is
        % still negative (pump already off, glucose too high), or above qmax
        % while the error is still positive (pump already maxed, glucose too low).
        % In those cases adding the error would only push the integral further
        % in a direction the pump can't follow, so we skip it.
        pump_off_and_falling  = (v < 0)    && (e < 0);
        pump_maxed_and_rising = (v > qmax) && (e > 0);
        if ~pump_off_and_falling && ~pump_maxed_and_rising
          I = I + e*Ts;                 % only add the error if the pump isn't stuck at a limit
        end
      end

      u = Kp*e + Ki*I;                  % PI controller (q_PI)
      u = min(max(u, 0), qmax);         % q_new = max(0, q_PI): pump can't go below 0 or above qmax
      next_read = next_read + Ts;
    end
    q(k) = u;                           % pump keeps this rate until the next reading

    % step the model forward one second with RK4
    % (RK4 averages four slope estimates per step, so it is more accurate than Euler)
    % f gives [dx/dt; dy/dt] for a given insulin xx and glucose yy
    f = @(xx, yy) [-alpha*xx + beta*yy;  u - gamma*xx - eta*yy];
    k1 = f(x(k),              y(k));
    k2 = f(x(k) + dt/2*k1(1), y(k) + dt/2*k1(2));
    k3 = f(x(k) + dt/2*k2(1), y(k) + dt/2*k2(2));
    k4 = f(x(k) + dt*k3(1),   y(k) + dt*k3(2));
    x(k+1) = x(k) + dt/6*(k1(1) + 2*k2(1) + 2*k3(1) + k4(1));
    y(k+1) = y(k) + dt/6*(k1(2) + 2*k2(2) + 2*k3(2) + k4(2));
  end
  q(end) = q(end-1);                    % last point has no new reading, copy the previous rate

  Y(r, :) = y;
  Q(r, :) = q;
end

% ---- numbers for the report ----
% these are the values quoted in the Part (f) text
after30 = t > 0.5;      % skip the first 30 min (some runs start at 0.5 g/L)
after1h = t > 1;
after2h = t > 2;        % after glucose has settled

% y(0) = 1.6 with the original integral
fprintf('y(0) = 1.6, rule 0: lowest glucose = %.3f g/L\n', min(Y(121, after30)));

% the 60 random runs, for rule 1 and rule 2
for rule = 1:2
  rows = (rule-1)*60 + (1:60);          % rule 1 is rows 1-60, rule 2 is rows 61-120
  G = Y(rows, :);

  % lowest glucose in any of the 60 runs (after the first 30 min)
  lowest     = min(min(G(:, after30)));
  % how many runs stayed between 0.8 and 1.3 g/L for the whole night after hour 1
  stayed_in  = sum(all(G(:, after1h) >= 0.8 & G(:, after1h) <= 1.3, 2));
  % how many runs dropped below 1.0 g/L after hour 2 (the late drop from rule 1)
  late_drops = sum(min(G(:, after2h), [], 2) < 1.0);

  % slowest time for a run to get into 0.8 to 1.3 g/L
  slowest = 0;
  for j = 1:60
    first_in = find(G(j, :) >= 0.8 & G(j, :) <= 1.3, 1);
    slowest = max(slowest, 60*t(first_in));
  end

  fprintf('rule %d, 60 random y(0):\n', rule);
  fprintf('   lowest glucose               = %.3f g/L\n', lowest);
  fprintf('   in range all night after 1 hr = %d / 60\n', stayed_in);
  fprintf('   slowest time to get in range = %.1f min\n', slowest);
  fprintf('   runs with a late drop below 1.0 g/L = %d / 60\n', late_drops);
end

% ---- figure ----
% 2x2 figure: dashed lines mark the 0.8 to 1.3 g/L target range
figure;

% top left: the 60 random runs with rule 2
subplot(2, 2, 1); hold on
for j = 61:120
  plot(t, Y(j, :), 'Color', [0.55 0.7 0.95]);
end
plot([0 T], [0.8 0.8], 'k--');
plot([0 T], [1.3 1.3], 'k--');
set(gca, 'YLim', [0.4 1.7], 'XLim', [0 T]);
xlabel('time asleep [hr]'); ylabel('glucose y(t) [g/L]');
title('60 random y(0), integral stops when pump saturated');
grid on

% other three panels: glucose (blue, left axis) and pump (red, right axis)
runs   = [121, 122, 123];
titles = {'y(0) = 1.6 g/L, original integral', ...
          'y(0) = 0.5 g/L, integral = 0 if y > 1.05', ...
          'y(0) = 0.5 g/L, integral stops when pump saturated'};
for p = 1:3
  r = runs(p);
  subplot(2, 2, p + 1);
  [ax, h1, h2] = plotyy(t, Y(r, :), t, Q(r, :));
  set(h1, 'Color', 'b', 'LineWidth', 1.5);
  set(h2, 'Color', 'r', 'LineWidth', 1);
  hold(ax(1), 'on');
  plot(ax(1), [0 T], [0.8 0.8], 'k--');
  plot(ax(1), [0 T], [1.3 1.3], 'k--');
  set(ax(1), 'YLim', [0.4 1.7], 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(Q(r, :))], 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), titles{p});
  grid(ax(1), 'on');
end
