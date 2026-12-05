% Final Project part b 

alpha = [2,1,0.7,0.9]; % (1/hr)
beta = [0.00,0.01,0.00,0.00]; % (units/(hr*g))
gamma = [0.25,0.15,0.22,0.2]; % (g/(hr*units))  
eta = [1.2,0.8,1.1,1.5]; % (1/hr) 

% define range of relevant frequencies
w = logspace(-2,2,1000); % rad/hr
s = 1j * w; 

figure;
hold on;

% loop through all patients
for i=1:4
    % define H(jw) for each patient
    H = (s+alpha(i))./((s+eta(i)).*(s+alpha(i))+beta(i).*gamma(i));
    
    % plot w on a log scale against the magnitude of H(jw)
    semilogx(w,abs(H),'LineWidth',2); 
end 

set(gca, 'XScale', 'log');
xlabel('Angular frequency (rad/hr)');
ylabel('|H(j\omega)|');
% title('|H(j\omega)| vs. Angular frequency (rad/hr) for four patients');
legend('Patient 1', 'Patient 2', 'Patient 3', 'Patient 4');
fontsize(16,"points");
