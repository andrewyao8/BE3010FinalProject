% Part c
% pole-zero plot and ROC for each patient

% from problem statement
alpha = [2, 1, 0.7, 0.9];         % (1/hr)
beta  = [0.00, 0.01, 0.00, 0.00]; % (units/(hr*g))
gamma = [0.25, 0.15, 0.22, 0.2];  % (g/(hr*units))
eta   = [1.2, 0.8, 1.1, 1.5];     % (1/hr)

figure;

% loop through every patient
for i = 1:4
  subplot(2, 2, i);

  % H(s) = (s + alpha) / (s^2 + (alpha+eta)s + alpha*eta + beta*gamma)
  num = [1, alpha(i)];
  den = [1, alpha(i) + eta(i), alpha(i)*eta(i) + beta(i)*gamma(i)];

  % zeros are roots of the numerator, poles are roots of the denominator
  zero_vals = roots(num);
  pole_vals = roots(den);
  fprintf('patient %d: poles %s, zeros %s\n', i, mat2str(pole_vals', 3), mat2str(zero_vals', 3));

  % when beta = 0 the zero lands on the pole at -alpha and cancels it
  cancelled = zeros(size(pole_vals));
  for k = 1:length(zero_vals)
    for j = 1:length(pole_vals)
      if abs(zero_vals(k) - pole_vals(j)) < 1e-9
        cancelled(j) = 1;
      end
    end
  end

  % causal system, so ROC is to the right of the rightmost pole that isn't cancelled
  roc_edge = -100;
  for j = 1:length(pole_vals)
    if cancelled(j) == 0 && real(pole_vals(j)) > roc_edge
      roc_edge = real(pole_vals(j));
    end
  end

  % shade the ROC
  fill([roc_edge 0.5 0.5 roc_edge], [-0.5 -0.5 0.5 0.5], [0.85 0.93 1], 'EdgeColor', 'none');
  hold on
  plot([roc_edge roc_edge], [-0.5 0.5], 'b--');   % ROC boundary

  % real and imaginary axes
  plot([-2.5 0.5], [0 0], 'Color', [0.5 0.5 0.5]);
  plot([0 0], [-0.5 0.5], 'k-', 'LineWidth', 2);

  % poles (red x) and zeros (blue o)
  plot(real(pole_vals), imag(pole_vals), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
  plot(real(zero_vals), imag(zero_vals), 'bo', 'MarkerSize', 8, 'LineWidth', 1.5);

  xlim([-2.5 0.5]);
  ylim([-0.5 0.5]);
  grid on
  xlabel('Re(s) [1/hr]');
  ylabel('Im(s)');
  title(sprintf('Patient %d: ROC Re(s) > %.2f', i, roc_edge));
end
