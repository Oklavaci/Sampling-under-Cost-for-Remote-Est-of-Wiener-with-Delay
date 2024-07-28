clear;
SIZE = 1e+4 /2; % Size of the seed array for the normal distribution
RESOLUTION_E = (4e-2) *5 ; % Resolution for the range of e (error)
RESOLUTION_Z = (1e-2) *5; % Resolution for the range of z (waiting time)
MAX_E = 25; % Maximum value for e
MAX_Z = 10; % Maximum value for z
range_e = 0:RESOLUTION_E:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION_Z:MAX_Z;
len_z = length(range_z);

%% PARAMATERS
NUM_OF_ITERATIONS = 15;
lambda = 10;
cs = [0.1,1,10];
ct = [0.1,1,10];
varY = [0, 0.1, 1, 1.5, 2.5];

%% SIMULATION
k=1;
[o1, o2, o3] = sampling_sim(lambda,cs(2),ct(1),varY(5),NUM_OF_ITERATIONS,SIZE,RESOLUTION_E,RESOLUTION_Z,MAX_E,MAX_Z);
f(k,:,:)=o1; g(k,:,:)=o2; mse_values(k,:,:)=o3;
k=k+1;

[o1, o2, o3] = sampling_sim(lambda,cs(2),ct(2),varY(5),NUM_OF_ITERATIONS,SIZE,RESOLUTION_E,RESOLUTION_Z,MAX_E,MAX_Z);
f(k,:,:)=o1; g(k,:,:)=o2; mse_values(k,:,:)=o3;
k=k+1;

[o1, o2, o3] = sampling_sim(lambda,cs(2),ct(3),varY(5),NUM_OF_ITERATIONS,SIZE,RESOLUTION_E,RESOLUTION_Z,MAX_E,MAX_Z);
f(k,:,:)=o1; g(k,:,:)=o2; mse_values(k,:,:)=o3;
k=k+1;

%% PLOTS
% Plot optimal waiting time for different error values
figure
plot(range_e, f(1,:)); hold on
plot(range_e, f(2,:)); hold on
plot(range_e, f(3,:)); 
xlabel('Error (e)')
ylabel('Optimal Waiting Time (z)')
title('Optimal Waiting Time for Different Error Values')
legend(arrayfun(@(x) ['ct = ', num2str(x)], ct, 'UniformOutput', false));
grid on


% Plot cost values over iterations
figure
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e, g(1,:,itr)); hold on
end
xlabel('Error (e)')
ylabel('Cost (g)')
title(['Cost Values Over Iterations, \lambda = ', num2str(lambda), ', c_{s} = ', num2str(cs)])
legend(arrayfun(@(x) ['Iteration ', num2str(x)], 1:NUM_OF_ITERATIONS, 'UniformOutput', false))
grid on

figure
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e, g(2,:,itr)); hold on
end
xlabel('Error (e)')
ylabel('Cost (g)')
title(['Cost Values Over Iterations, \lambda = ', num2str(lambda), ', c_{s} = ', num2str(cs)])
legend(arrayfun(@(x) ['Iteration ', num2str(x)], 1:NUM_OF_ITERATIONS, 'UniformOutput', false))
grid on

figure
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e, g(3,:,itr)); hold on
end
xlabel('Error (e)')
ylabel('Cost (g)')
title(['Cost Values Over Iterations, \lambda = ', num2str(lambda), ', c_{s} = ', num2str(cs)])
legend(arrayfun(@(x) ['Iteration ', num2str(x)], 1:NUM_OF_ITERATIONS, 'UniformOutput', false))
grid on


% Plot MSE vs Iterations
figure
plot(1:NUM_OF_ITERATIONS, mse_values(1,:), '-o', 'DisplayName', 'Optimal Policy'); hold on
plot(1:NUM_OF_ITERATIONS, mse_values(2,:), '-o', 'DisplayName', 'Optimal Policy'); hold on
plot(1:NUM_OF_ITERATIONS, mse_values(3,:), '-o', 'DisplayName', 'Optimal Policy'); 
xlabel('Iteration')
ylabel('MSE')
title('MSE vs Iterations')
legend('show')
grid on

save([num2str(lambda),'_lambda','_cs',num2str(cs(2)),'different_ct','.mat'])