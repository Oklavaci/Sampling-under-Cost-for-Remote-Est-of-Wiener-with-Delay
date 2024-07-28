function [f, g, mse_values] = sampling_sim(lambda,cs,ct,varY,NUM_OF_ITERATIONS,SIZE,RESOLUTION_E,RESOLUTION_Z,MAX_E,MAX_Z)
tic
%% Initialize parameters

seed = sqrt(varY) * norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)));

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

    save([num2str(NUM_OF_ITERATIONS),'_Iterations','sim_lambda', num2str(lambda), '_cs', num2str(cs), '_ct', num2str(ct), '_varY', num2str(varY),'.mat'])
end
toc

