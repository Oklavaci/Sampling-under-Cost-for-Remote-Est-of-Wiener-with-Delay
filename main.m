load('params.mat');

tic
sigma_values = 0:0.05:2; % Range of scale parameter sigma
variance_values = sigma_values .^ 2; % Calculate variance
mse_optimal = zeros(length(sigma_values), 1);
mse_uniform = zeros(length(sigma_values), 1);

for s = 1:length(sigma_values)
    sigma = sigma_values(s);

    % Generate log-normal delays
    seed = exp(sigma * norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)))) / exp(0.5 * sigma^2);

    % Initialize arrays
    g0 = zeros(len_e + 1, 1); % Initial cost array
    g = zeros(len_e, NUM_OF_ITERATIONS); % Array to store the cost values for each iteration

    %% Find g1
    h = zeros(len_e, len_z); % Cost matrix for each combination of e and z
    f = zeros(len_e, 1); % Optimal z values for each e
    opt_g0 = zeros(len_e, 1); % Minimum cost for each e

    % Compute h and opt_g0 for the first iteration
    for inde = 1:len_e
        e = range_e(inde);
        for indz = 1:len_z
            z = range_z(indz);
            E = min(MAX_E, (sqrt(e) + sqrt(z) * seed) .^ 2);
            h(inde, indz) = sum(g0(floor(E / RESOLUTION_E) + 1)) / SIZE + (lambda - e - z) ^ 2 / 2;
        end
        [opt_g0(inde), f(inde)] = min(h(inde, :));
    end
    f = range_z(f);

    sampling_diff = ct + cs - (lambda - range_e) .^ 2 / 2;
    cur_g = min(0, sampling_diff' + opt_g0);
    g(:, 1) = cur_g;

    % Calculate MSE for the first iteration
    mse_optimal_iter = mean((cur_g) .^ 2);

    %% Find next g iteratively
    for itr = 2:NUM_OF_ITERATIONS
        h = zeros(len_e, len_z);
        f = zeros(len_e, 1);
        opt_g = zeros(len_e, 1);
        for inde = 1:len_e
            e = range_e(inde);
            for indz = 1:len_z
                h(inde, indz) = sum(cur_g(floor(min(MAX_E, (sqrt(e) + sqrt(range_z(indz)) * seed) .^ 2) / RESOLUTION_E) + 1)) / SIZE + (lambda - e - range_z(indz)) ^ 2 / 2;
            end
            [opt_g(inde), f(inde)] = min(h(inde, :));
        end
        f = range_z(f);

        sampling_diff = ct + cs - (lambda - range_e) .^ 2 / 2;
        cur_g = min(0, sampling_diff' + opt_g);
        g(:, itr) = cur_g;

        % Calculate MSE for the current iteration
        mse_optimal_iter = mean((cur_g) .^ 2);
    end

    % Uniform sampling policy for comparison
    uniform_g = zeros(len_e, 1);
    uniform_z = mean(f); % Fixed waiting time for uniform sampling
    
    for inde = 1:len_e
        e = range_e(inde);
        E = (sqrt(e) + sqrt(uniform_z) * seed) .^ 2;
        % Calculate the cost for uniform policy using the computed E values
        uniform_cost = (lambda - mean(E) - uniform_z) ^ 2 / 2 + cs + ct;
        uniform_g(inde) = uniform_cost;
    end
    mse_uniform_iter = mean(uniform_g);

    % Store MSE values for the current sigma
    mse_optimal(s) = mse_optimal_iter; 
    mse_uniform(s) = mse_uniform_iter;
end
toc

%mse_uniform = mse_uniform - mse_uniform(1);

%% Plot MSE vs Variance
figure
plot(variance_values, mse_optimal, '--', 'DisplayName', 'MSE Optimal Policy')
hold on
plot(variance_values(), mse_uniform, '-.', 'DisplayName', 'Periodic Sampling')
xlabel('Delay Variance (\sigma^2)')
ylabel('MSE')
legend('show')


save([num2str(lambda),'_lambda','_cs',num2str(cs),'_ct',num2str(ct),'.mat'])