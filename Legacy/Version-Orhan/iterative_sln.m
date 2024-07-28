tic
%% plot E[g(E_{k-1})]
lambda = 5;
cs = 1;
SIZE = 1e+4;
RESOLUTION = 2e-2;
MAX_E = 10;
MAX_Z = 10;
seed = randn(SIZE,1);
range_e = 0:RESOLUTION:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION:MAX_Z;
len_z = length(range_z);
g0 = zeros(len_e+1,1);
h = zeros(len_e,len_z);
f = zeros(len_e,1);
opt_g0 = zeros(len_e,1);
for inde = 1:len_e
    e = range_e(inde);
    % E = min(MAX_E,(sqrt(e) + seed*sqrt(range_z)).^2);
    % h(inde,:) = sum(g0(floor(E/RESOLUTION)+1),1)/SIZE + (lambda - e - range_z).^2/2;
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        %E(E > MAX_E) = MAX_E;
        h(inde,indz) = sum(g0(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g0(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2;
g1 = min(0,sampling_diff' + opt_g0);


%% FIND g2
h = zeros(len_e,len_z);
f = zeros(len_e,1);
opt_g1 = zeros(len_e,1);
for inde = 1:len_e
    e = range_e(inde);
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        h(inde,indz) = sum(g1(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g1(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2;
g2 = min(0,sampling_diff' + opt_g1);


%% FIND g3
h = zeros(len_e,len_z);
f = zeros(len_e,1);
opt_g2 = zeros(len_e,1);
for inde = 1:len_e
    e = range_e(inde);
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        h(inde,indz) = sum(g2(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g2(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2;
g3 = min(0,sampling_diff' + opt_g2);

%% FIND g4
h = zeros(len_e,len_z);
f = zeros(len_e,1);
opt_g3 = zeros(len_e,1);
for inde = 1:len_e
    e = range_e(inde);
    for indz = 1:len_z
        z = range_z(indz);
        E = min(MAX_E,(sqrt(e) + sqrt(z)*seed).^2);
        h(inde,indz) = sum(g3(floor(E/RESOLUTION)+1))/SIZE + (lambda - e - z)^2/2;
    end
    [opt_g3(inde),f(inde)] = min(h(inde,:));
end
f = range_z(f);

sampling_diff = cs - (lambda - range_e).^2/2;
g4 = min(0,sampling_diff' + opt_g3);
toc