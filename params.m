clear
%PARAMETERS
NUM_OF_ITERATIONS = 10;

cs = 2; 
ct = 5;
lambda = 10; % Lagrange multiplier

SIZE = 1e+4 /2 ; % Size of the seed array for the normal distribution
RESOLUTION_E = (4e-2) *5; % Resolution for the range of e (error)
RESOLUTION_Z = (1e-2) *5; % Resolution for the range of z (waiting time)
MAX_E = 20; % Maximum value for e
MAX_Z = 5; % Maximum value for z

range_e = 0:RESOLUTION_E:MAX_E;
len_e = length(range_e);
range_z = 0:RESOLUTION_Z:MAX_Z;
len_z = length(range_z);

save('params.mat');