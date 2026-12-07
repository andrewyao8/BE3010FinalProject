% Final Project part f
% random initial glucose between 0.5 and 1.6 g/L for patient 1
% pump can't remove glucose, so q_new = max(0, q_PI)
%
% three ways of implementing integral control:
%   rule 0: original PI controller from part e
%   rule 1: integral = 0 if y > 1.05
%   rule 2: integral stops accumulating only if the pump is saturated

% patient 1 from problem statement
alpha = 2;      % (1/hr)
beta = 0.00;    % (units/(hr*g))
gamma = 0.25;   % (g/(hr*units))
eta = 1.2;      % (1/hr)

% controller from part e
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

% 60 random initial glucose values between 0.5 and 1.6 g/L
rand('seed', 26);   % same random numbers every run
y0_random = 0.5 + 1.1*rand(1, 60);

% runs 1-60: rule 1, runs 61-120: rule 2 (same 60 starting values)
% runs 121-123 are the example nights for the figure
y0_list   = [y0_random,   y0_random,     1.6, 0.5, 0.5];
rule_list = [ones(1, 60), 2*ones(1, 60), 0,   1,   2  ];
nruns = length(y0_list);

Y = zeros(nruns, N+1);   % glucose for each run
Q = zeros(nruns, N+1);   % pump rate for each run

% loop through every run
for r = 1:nruns
  rule = rule_list(r);

  x = zeros(1, N+1);  y = zeros(1, N+1);  q = zeros(1, N+1);
  x(1) = 0.01;          % (U/L)
  y(1) = y0_list(r);    % (g/L)

  I = 0;          % accumulated error
  u = 0;          % pump rate
  next_read = 0;  % time of next sensor reading

  for k = 1:N

    % new sensor reading every 5 min, update pump rate
    if t(k) >= next_read - 1e-9
      e = d - y(k);   % positive error means glucose is too low

      if rule == 0
        I = I + e*Ts;

      elseif rule == 1
        % reset integral when glucose is above the setpoint
        if y(k) > d
          I = 0;
        else
          I = I + e*Ts;
        end

      elseif rule == 2
        % don't add to the integral if the pump is saturated
        % (q = 0 with negative error or q = qmax with positive error)
        v = Kp*e + Ki*(I + e*Ts);
        pump_off_and_falling  = (v < 0)    && (e < 0);
        pump_maxed_and_rising = (v > qmax) && (e > 0);
        if ~pump_off_and_falling && ~pump_maxed_and_rising
          I = I + e*Ts;
        end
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
end

% numbers for the report
after30 = t > 0.5;   % skip first 30 min
after1h = t > 1;
after2h = t > 2;

% y(0) = 1.6 with the original integral
fprintf('y(0) = 1.6, rule 0: lowest glucose = %.3f g/L\n', min(Y(121, after30)));

% compare rule 1 and rule 2 over the 60 random runs
for rule = 1:2
  rows = (rule-1)*60 + (1:60);
  G = Y(rows, :);

  lowest     = min(min(G(:, after30)));
  stayed_in  = sum(all(G(:, after1h) >= 0.8 & G(:, after1h) <= 1.3, 2));
  late_drops = sum(min(G(:, after2h), [], 2) < 1.0);   % drop after glucose settles

  % slowest time to get into 0.8 to 1.3 g/L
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

figure;

% top left: 60 random runs with rule 2
subplot(2, 2, 1); hold on
for j = 61:120
  plot(t, Y(j, :), 'Color', [0.55 0.7 0.95]);
end
% we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
plot([0 T], [0.8 0.8], 'k--');
plot([0 T], [1.3 1.3], 'k--');
set(gca, 'YLim', [0.4 1.7], 'XLim', [0 T]);
xlabel('time asleep [hr]'); ylabel('glucose y(t) [g/L]');
title('60 random y(0), integral stops when pump saturated');
grid on

% other three panels: glucose on left axis, pump rate on right axis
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
  set(ax(1), 'YLim', [0.4 1.7], 'YTickMode', 'auto', 'YColor', 'b', 'XLim', [0 T]);
  set(ax(2), 'YLim', [0 1.15*max(Q(r, :))], 'YTickMode', 'auto', 'YColor', 'r', 'XLim', [0 T]);
  ylabel(ax(1), 'glucose y(t) [g/L]');
  ylabel(ax(2), 'pump q(t) [g/(L hr)]');
  xlabel(ax(1), 'time asleep [hr]');
  title(ax(1), titles{p});
  grid(ax(1), 'on');
end
