% Part d

% treat s and t as mathematical variables
syms s t

% from problem statement
alpha = [2,1,0.7,0.9]; % (1/hr)
beta = [0.00,0.01,0.00,0.00]; % (units/(hr*g))
gamma = [0.25,0.15,0.22,0.2]; % (g/(hr*units))  
eta = [1.2,0.8,1.1,1.5]; % (1/hr) 

figure;
hold on;

% loop through every patient
for i = 1:4
    Y = (s + alpha(i) - 0.01*gamma(i)) / ((s + alpha(i))*(s + eta(i)) + beta(i)*gamma(i));
    
    % take inverse Laplace
    y = ilaplace(Y, s, t);

    % plot glucose concentration (y) from 0 to 8 hours
    fplot(y, [0 8]);
end

% we care about the patient's blood glucose staying between 0.8 and 1.3 g/L
yline(0.8, '--r');
yline(1.3, '--r');

xlabel('Time (hours)');
ylabel('Glucose concentration (g/L)');
legend('Patient 1', 'Patient 2', 'Patient 3', 'Patient 4');
fontsize(16,"points");