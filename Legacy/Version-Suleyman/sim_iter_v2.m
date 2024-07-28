tic
%% Initialize parameters
lambda = 1; % Lagrange multiplier
cs = 10; % Sampling cost
ct = 5; % Transmission cost
NUM_OF_ITERATIONS = 10; % Number of iterations for the optimization
SIZE = 1e+4; % Size of the seed array for the normal distribution
RESOLUTION_E = (4e-2) *5; % Resolution for the range of e (error)
RESOLUTION_Z = (1e-2) *5; % Resolution for the range of z (waiting time)
MAX_E = 20; % Maximum value for e
MAX_Z = 5; % Maximum value for z

% Generate seed values for normal distribution
seed = norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)));

% Define ranges and lengths for e and z
range_e = 0:RESOLUTION_E:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION_Z:MAX_Z;
len_z = length(range_z);

% Initialize g0 and g arrays
g0 = zeros(len_e+1,1); % Initial cost array
g = zeros(len_e,NUM_OF_ITERATIONS); % Array to store the cost values for each iteration

%% Find g1
h = zeros(len_e,len_z); % Cost matrix for each combination of e and z
f = zeros(len_e,1); % Optimal z values for each e
opt_g0 = zeros(len_e,1); % Minimum cost for each e

% Compute h and opt_g0 for the first iteration
for inde = 1:len_e
    e = range_e(inde);
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        h(inde,indz) = sum(g0(floor(E/RESOLUTION_E)+1))/SIZE + (lambda - e - z)^2/2 + ct;
    end
    [opt_g0(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2 + ct;
cur_g = min(0,sampling_diff' + opt_g0);
g(:,1) = cur_g;

%% Find next g iteratively
for itr = 2:NUM_OF_ITERATIONS
    h = zeros(len_e,len_z);
    f = zeros(len_e,1);
    opt_g = zeros(len_e,1);
    for inde = 1:len_e
        e = range_e(inde);
        for indz = 1:len_z
            h(inde,indz) = sum(cur_g(floor(min(MAX_E,(sqrt(e) + sqrt(range_z(indz))*seed).^2)/RESOLUTION_E)+1))/SIZE + (lambda - e -  range_z(indz))^2/2 + ct;
        end
        [opt_g(inde),f(inde)] = min(h(inde,:));
    end
    f = range_z(f);
    
    sampling_diff = cs - (lambda - range_e).^2/2 + ct;
    cur_g = min(0,sampling_diff' + opt_g);
    g(:,itr) = cur_g;
end
toc

%% Plots
figure
plot(range_e, f)
xlabel('Error (e)')
ylabel('Optimal Waiting Time (z)')
title('Optimal Waiting Time for Different Error Values')
grid on

figure
hold on
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e, g(:,itr))
end
xlabel('Error (e)')
ylabel('Cost (g)')
title(['Cost Values Over Iterations, \lambda = ', num2str(lambda), ', c_{s} = ', num2str(cs), ', c_{\tau} = ', num2str(ct)])
legend(arrayfun(@(x) ['Iteration ', num2str(x)], 1:NUM_OF_ITERATIONS, 'UniformOutput', false))
grid on
hold off

save([num2str(NUM_OF_ITERATIONS),'_iterations_lambda',num2str(lambda),'_cs',num2str(cs),'_ct',num2str(ct),'.mat'])
