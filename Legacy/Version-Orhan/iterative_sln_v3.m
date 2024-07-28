tic
%% initialize
lambda = 5;
cs = 0.001;
NUM_OF_ITERATIONS = 10;
SIZE = 1e+4;
RESOLUTION = 4e-2;
MAX_E = 20;
MAX_Z = 20;
%seed = randn(SIZE,1);
seed = norminv(1/(2*SIZE):1/SIZE:(1-1/(2*SIZE)));
range_e = 0:RESOLUTION:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION:MAX_Z;
len_z = length(range_z);
g0 = zeros(len_e+1,1);
g = zeros(len_e,NUM_OF_ITERATIONS);

%% Find g1
h = zeros(len_e,len_z);
f = zeros(len_e,1);
opt_g0 = zeros(len_e,1);
for inde = 1:len_e
    e = range_e(inde);
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        h(inde,indz) = sum(g0(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g0(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2;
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
            z = range_z(indz);
            E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
            h(inde,indz) = sum(cur_g(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
        end
        [opt_g(inde),f(inde)] = min(h(inde,:));
    end
    f = range_z(f);
    
    sampling_diff = cs - (lambda - range_e).^2/2;
    cur_g = min(0,sampling_diff' + opt_g);
    g(:,itr) = cur_g;
end
toc

%% plots
figure
plot(range_e,f)
%figure
%plot(range_e,opt_g)
figure
for itr = 1:NUM_OF_ITERATIONS
    plot(range_e,g(:,itr))
    hold on
end
title(['\lambda=',num2str(lambda),',c_{s}=',num2str(cs)])
save(['ten_iterations_lambda',num2str(lambda),'_cs',num2str(cs),'.mat'])