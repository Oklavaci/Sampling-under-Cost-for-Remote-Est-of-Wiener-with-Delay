tic
%% Initialize parameters
cs = 0.5; ct = cs*6;
lambda = 5; % Lagrange multiplier
SIZE = 1e+4 /2; % Size of the seed array for the normal distribution
RESOLUTION_E = (4e-2) *5; % Resolution for the range of e (error)
RESOLUTION_Z = (1e-2) *5; % Resolution for the range of z (waiting time)
MAX_E = 16; % Maximum value for e
MAX_Z = 8; % Maximum value for z
NUM_OF_ITERATIONS = 10;

varY = 0.2; % Define the variance of the delay
seed = sqrt(varY) * norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)));
%seed = norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)));

range_e = 0:RESOLUTION_E:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION_Z:MAX_Z;
len_z = length(range_z);

% Initialize arrays
g0 = zeros(len_e+1,1); % Initial cost array
g = zeros(len_e,NUM_OF_ITERATIONS); % Array to store the cost values for each iteration

% Array to store MSE values
mse_values = zeros(1, NUM_OF_ITERATIONS);
mse_uniform = zeros(1, NUM_OF_ITERATIONS); % MSE for uniform sampling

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
        h(inde,indz) = sum(g0(floor(E/RESOLUTION_E)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g0(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = ct + cs - (lambda - range_e).^2/2;
cur_g = min(0,sampling_diff' + opt_g0);
g(:,1) = cur_g;

% Calculate MSE for the first iteration
mse_values(1) = mean((cur_g).^2);

% Uniform sampling policy for comparison
uniform_g = zeros(len_e,1);
uniform_z = mean(f); % Fixed waiting time for uniform sampling
for inde = 1:len_e
    e = range_e(inde);
    E = min(MAX_E, (sqrt(e) + sqrt(uniform_z)*seed).^2);
    uniform_g(inde) = sum(g0(floor(E/RESOLUTION_E)+1))/SIZE + (lambda - e - uniform_z)^2/2;
end
mse_uniform(1) = mean((uniform_g).^2);

%% Find next g iteratively
for itr = 2:NUM_OF_ITERATIONS
    h = zeros(len_e,len_z);
    f = zeros(len_e,1);
    opt_g = zeros(len_e,1);
    for inde = 1:len_e
        e = range_e(inde);
        for indz = 1:len_z
            h(inde,indz) = sum(cur_g(floor(min(MAX_E,(sqrt(e) + sqrt(range_z(indz))*seed).^2)/RESOLUTION_E)+1))/SIZE + (lambda - e -  range_z(indz))^2/2;
        end
        [opt_g(inde),f(inde)] = min(h(inde,:));
    end
    f = range_z(f);
    
    sampling_diff = ct + cs - (lambda - range_e).^2/2;
    cur_g = min(0,sampling_diff' + opt_g);
    g(:,itr) = cur_g;

    % Calculate MSE for the current iteration
    mse_values(itr) = mean((cur_g).^2);

    % Uniform sampling policy for comparison
    for inde = 1:len_e
        e = range_e(inde);
        E = min(MAX_E, (sqrt(e) + sqrt(uniform_z)*seed).^2);
        uniform_g(inde) = sum(g0(floor(E/RESOLUTION_E)+1))/SIZE + (lambda - e - uniform_z)^2/2;
    end
    mse_uniform(itr) = mean((uniform_g).^2);
end
toc

%% Plots

% Plot optimal waiting time for different error values
figure
plot(range_e, f)
xlabel('Error (e)')
ylabel('Optimal Waiting Time (z)')
title('Optimal Waiting Time for Different Error Values')
grid on

% Plot cost values over iterations
figure
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e, g(:,itr))
    hold on
end
xlabel('Error (e)')
ylabel('Cost (g)')
title(['Cost Values Over Iterations, \lambda = ', num2str(lambda), ', c_{s} = ', num2str(cs)])
legend(arrayfun(@(x) ['Iteration ', num2str(x)], 1:NUM_OF_ITERATIONS, 'UniformOutput', false))
grid on

% Plot MSE vs Iterations
figure
plot(1:NUM_OF_ITERATIONS, mse_values, '-o', 'DisplayName', 'Optimal Policy')
hold on
plot(1:NUM_OF_ITERATIONS, mse_uniform, '-x', 'DisplayName', 'Uniform Policy')
xlabel('Iteration')
ylabel('MSE')
title('MSE vs Iterations')
legend('show')
grid on

% Save results
save([num2str(NUM_OF_ITERATIONS),'_Iterations','sim_lambda', num2str(lambda), '_cs', num2str(cs), '.mat'])
