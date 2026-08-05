clear all; clc

%--------------------------------------------------------------------------
%% 1. Calculating Temperature Distribution with Explicit Method

X0 = 0.06;   % m
Y0 = 0.02;   % m
Z = 0.005;   % m
h1 = 10;     % W/(m^2°C)
h2 = 70;     % W/(m^2°C)
u = 5;       % m/s
A1 = 2 * 6 *  10^(-4); % m^2
A2 = 2 * 0.3 * 10^(-4); % m^2
A3 = 5 * 6 * 10^(-4); % m^2
A4 = 5 * 2 * 10^(-4); % m^2
Cp = 1.005;  % Kj/kg.k
k = 2;       % W/(m°C)
T_ambient = 25; % °C
T_down = 90; % °C
T_Air_in = 25; % °C
T_Air_out_old = 100; % initial guess for Exit Air

% Grid setup
n = input('Please enter the number of nodes in the x direction for explicit metod: ');   % number of nodes in x axis  
m = input('Please enter the number of nodes in the y direction for explicit method: ');   % number of nodes in y axis
dx = X0/(n-1); % Grid spacing in x direction
dy = Y0/(m-1); % Grid spacing in y direction
dz = Z; % thickness

% Definition of T Matrices
T_old = T_ambient * ones(m,n);
T_new = T_ambient * ones(m,n);

% Calculation Error
Error1 = 1;
Error2 = 1;
Error3 = 1;

while Error1 > 10^(-6) || Error2 > 10^(-6) || Error3 > 10^(-6)
    % For upper left node (1,1)
    T_new(1,1) = ((k/2 * dy/(dx)) * T_old(1,2) + (k/2 * dx/(dy)) * T_old(2,1) + h1 * dx/2 * T_ambient +  h1 * dy/2 * T_ambient) / (k * dy/(2 * dx)+ k * dx/(2 * dy) + h1 * dx/2 + h1 * dy/2);

    % For upper right node (1,n)
    T_new(1,n) = ((k/2 * dy/(dx)) * T_old(1,n-1) + (k/2 * dx/(dy)) * T_old(2,n) + h1 * dx/2 * T_ambient +  h1 * dy/2 * T_ambient) / (k * dy/(2*dx)+ k * dx/(2*dy) + h1 * dx/2 + h1 * dy/2);

    % For Nodes (m,m) to (m,n) / down
    for j = 1 : n
        T_new(m, j) = T_down;
    end

    % For Nodes (1,2) to (1,n-1) / up
    for j = 2 : n-1
        T_new(1,j) = (k * dy/(2 * dx) * T_old(1,j+1) + k * dy/(2 * dx) * T_old(1,j-1) + (k * dx/dy) * T_old(2,j) +  h1 * dx * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dx);
    end

    % For Nodes (2,n) to (m-1,n) / right
    for i = 2 : m-1
        T_new(i,n) = (k * dx/(2 * dy) * (T_old(i-1,n) + T_old(i+1,n)) + (k * dy/dx) * T_old(i,n-1) +  h1 * dy * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dy);
    end

    % For Nodes (2,1) to (m-1,1) / left
    for i = 2 : m-1
        T_new(i,1) = ((k * dx/(2 * dy)) * (T_old(i-1,1) + T_old(i+1,1)) + (k * dy/dx) * T_old(i,2) +  h1 * dy * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dy);
    end

    % For Inner Nodes
    sum_inner_temp = 0; % Initialize sum of inner temperatures
    count_inner_nodes = 0; % Initialize counter for inner nodes

    for i = 2:m-1
        for j = 2:n-1
            X = (j-1) * dx; % m
            T_Air_cooling_old = ((T_Air_out_old - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
            T_new(i,j) = ((k * dx * dz / dy) * (T_old(i+1,j) + T_old(i-1,j)) + (k * dy * dz / dx) * (T_old(i,j+1) + T_old(i,j-1)) +  h1 * dx * dy * T_ambient + h2 * dx * dy * T_Air_cooling_old) / (2 * k * dy * dz / dx + 2 * k * dx * dz / dy + h1 * dx * dy + h2 * dx * dy);
            % Accumulate sum and count of inner temperatures
            sum_inner_temp = sum_inner_temp + T_new(i,j);
            count_inner_nodes = count_inner_nodes + 1;
        end
    end

    % Calculate average temperature of inner nodes
    T_avg_inner = sum_inner_temp / count_inner_nodes;

    % Calculating new exit temperature
    T_Air_out_new = (2 * A1 * h2 * T_avg_inner - A2 * u * Cp * T_Air_in) / (2 * A1 * h2 - A2 * u * Cp);

    % Calculating new air cooling temperature
    T_Air_cooling_new = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X

    % Calculation of Errors
    max_error = max(max(abs(T_new - T_old)));
    max_error_T_out = abs(T_Air_out_new - T_Air_out_old);
    max_error_T_Air_cooling = abs(T_Air_cooling_new - T_Air_cooling_old);

    Error1 = max_error;
    Error2 = max_error_T_out;
    Error3 = max_error_T_Air_cooling;

    T_old = T_new;
    T_Air_out_old = T_Air_out_new;
    T_Air_cooling_old = T_Air_cooling_new;
end


%% Plotting The Temperature Gradients

figure
x = 0:dx:0.06;
y = 0:dy:0.02;
colormap(jet);
surf(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Temperature Gradient')

figure
colormap(jet);
contourf(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Temperature Gradient')

figure
colormap(jet);
contour(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Temperature Gradient')

%% Plotting the Air Temperature Profile

X_air = 0:dx:0.06;
T_air_profile = ((T_Air_out_new - T_Air_in) / 0.06) * X_air + 25;

figure
plot(X_air, T_air_profile, 'LineWidth', 2);
xlabel('Length (m)');
ylabel('Air Temperature (°C)');
title('Air Temperature Profile along the Length');
grid on;

%% Calculate Heat Transfer Rate

% Initialize total heat transfer
total_heat_transfer = 0;

% For upper left node (1,1)
q1 = h1 * dx/2 * Z * (T_new(1,1) - T_ambient) + h1 * dy/2 * Z * (T_new(1,1) - T_ambient);
total_heat_transfer = total_heat_transfer + q1;

% For upper right node (1,n)
q2 = h1 * dx/2 * Z * (T_new(1,n) - T_ambient) + h1 * dy/2 * Z * (T_new(1,n) - T_ambient);
total_heat_transfer = total_heat_transfer + q2;

% For Nodes (1,2) to (1,n-1) / up
for j = 2 : n-1
    q3 = h1 * dx * dz * (T_new(1,j) - T_ambient);
    total_heat_transfer = total_heat_transfer + q3;
end

% For Nodes (2,n) to (m-1,n) / right
for i = 2 : m-1
    q4 = h1 * dx * dz * (T_new(i,n) - T_ambient);
    total_heat_transfer = total_heat_transfer + q4;
end

% For Nodes (2,1) to (m-1,1) / left
for i = 2 : m-1
    q5 = h1 * dx * dz * (T_new(i,1) - T_ambient);
    total_heat_transfer = total_heat_transfer + q5;
end

% For Inner Nodes
for i = 2:m-1
    for j = 2:n-1
        X = (j-1) * dx; % m
        T_Air_cooling = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
        q6 = h2 * dx * dy * (T_new(i,j) - T_Air_cooling) + h1 * dx * dy * (T_new(i,j) - T_ambient);
        total_heat_transfer = total_heat_transfer + q6;
    end
end

% Display total heat transfer rate
disp(['Total heat transfer: ', num2str(total_heat_transfer), ' W']);

% Display the results
disp(['Exit air temperature(°C): ', num2str(T_Air_out_new)]);

%% Fan Optimization for Rectangular Fins

% Initial parameters
% x(1) = v;  % Optimal Air velocity
% x(2) = t;  % Optimal Fin thickness
% x(3) = d;  % Optimal Distance between fins

T_down= 90; % °C
fin_height = 0.02; % m - height of the fin (assumed constant)

% Heat transfer area function for rectangular fins
A_rectangular1 = @(t) (t * fin_height);
A_rectangular2 = @(t) (t * fin_height);
A_rectangular3 = @(t) (t * X0);
A_rectangular4 = (X0*Y0);
A_rectangular5 = (X0*Y0);
T_back_surface = @(v,d) ((2 * d * 10^(-4) * v * Cp * T_Air_in) - (2 * d * 10^(-4) * v * Cp * T_Air_out_old) + (2 * A_rectangular4 *h2*(T_Air_out_old-T_avg_inner)));

% Objective function (Total Heat transfer)

% For upper left node (1,1)
q1 = @(t) - (h1 * dx/2 * t * (T_new(1,1) - T_ambient) + h1 * dy/2 * t * (T_new(1,1) - T_ambient));

% For upper right node (1,n)
q2 = @(t) - (h1 * dx/2 * t * (T_new(1,n) - T_ambient) + h1 * dy/2 * t * (T_new(1,n) - T_ambient));

% for left surface , Nodes (2,1) to (m-1,1)
for i = 2 : m-19
   q3 = @(t) - (h1 * A_rectangular1(x(2)) * (T_new(1,j) - T_ambient));
end
% for right surface , Nodes (2,n) to (m-1,n)
for i = 2 : m-1
   q4 = @(t) - (h1 * A_rectangular2(x(2)) * (T_new(1,j) - T_ambient));
end
% for front surface and back surface
for i = 2:m-1
    for j = 2:n-1
        X = (j-1) * dx; % m
        T_Air_cooling = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
        q5 = @(v,d) - (h1 * A_rectangular4 * (T_new(i,j) - T_ambient) + h2 * A_rectangular5 *(T_new(i,j)- T_back_surface(x(1), x(3))));
    end
end

objective = @(x,t,d) - (q1(x(2)) + q2(x(2)) + q3(x(2)) + q4(x(2)) + q5(x(1),x(3)))/(1.25e-3 * (x(1))^3);

% Constraints
lb = [0.1, 0.001, 0.01]; % Lower bounds for [air velocity, fin thickness, distance between fins]
ub = [1, 0.01, 0.1];  % Upper bounds for [air velocity, fin thickness, distance between fins]

% Optimization using Genetic Algorithm
options = optimoptions('ga','Display','none','PopulationSize',50,'MaxGenerations',100);
[x, fval] = ga(objective, 3, [], [], [], [], lb, ub, [], options);

% Results
v_optimal = x(1);
t_optimal = x(2);
d_optimal = x(3);
q1_optimal = (h1 * dx/2 * t_optimal * (T_new(1,1) - T_ambient) + h1 * dy/2 * t_optimal * (T_new(1,1) - T_ambient));
q2_optimal = (h1 * dx/2 * t_optimal * (T_new(1,n) - T_ambient) + h1 * dy/2 * t_optimal * (T_new(1,n) - T_ambient));
q3_optimal = (h1 * A_rectangular3(t_optimal) * (T_new(1,j) - T_ambient));
q4_optimal = (h1 * A_rectangular4 * (T_new(i,j) - T_ambient) + h2 * A_rectangular5 *(T_new(i,j)- T_back_surface(v_optimal, d_optimal)));
Q_optimal = q1_optimal + q2_optimal + q3_optimal + q4_optimal;
P_optimal = 1.25e-3 * v_optimal^3;

disp(['Optimal air velocity: ', num2str(v_optimal), ' m/s']);
disp(['Optimal fin thickness: ', num2str(t_optimal), ' m']);
disp(['Optimal distance between fins: ', num2str(d_optimal), ' m']);
disp(['Total heat transfer after Optimization: ', num2str(Q_optimal), ' W']);
disp(['Fan power consumption: ', num2str(P_optimal), ' W']);
disp(['Heat transfer to power consumption ratio(Q/p): ', num2str(Q_optimal / P_optimal)]);




% Calculating Fin properties after Optimization

X0 = 0.06;   % m
Y0 = 0.02;   % m
Z = 0.0010021;   % m
h1 = 10;     % W/(m^2°C)
h2 = 70;     % W/(m^2°C)
u = 1;       % m/s
A1 = 2 * 6 *  10^(-4); % m^2
A2 = 2 * 0.052508 * 10^(-4); % m^2
A3 = 5 * 6 * 10^(-4); % m^2
A4 = 5 * 2 * 10^(-4); % m^2
Cp = 1.005;  % Kj/kg.k
k = 2;       % W/(m°C)
T_ambient = 25; % °C
T_down = 90; % °C
T_Air_in = 25; % °C
T_Air_out_old = 100; % initial guess for Exit Air

% Grid setup
dx = X0/(n-1); % Grid spacing in x direction
dy = Y0/(m-1); % Grid spacing in y direction
dz = Z; % thickness

% Definition of T Matrices
T_old = T_ambient * ones(m,n);
T_new = T_ambient * ones(m,n);

% Calculation Error
Error1 = 1;
Error2 = 1;
Error3 = 1;

while Error1 > 10^(-6) || Error2 > 10^(-6) || Error3 > 10^(-6)
    % For upper left node (1,1)
    T_new(1,1) = ((k/2 * dy/(dx)) * T_old(1,2) + (k/2 * dx/(dy)) * T_old(2,1) + h1 * dx/2 * T_ambient +  h1 * dy/2 * T_ambient) / (k * dy/(2 * dx)+ k * dx/(2 * dy) + h1 * dx/2 + h1 * dy/2);

    % For upper right node (1,n)
    T_new(1,n) = ((k/2 * dy/(dx)) * T_old(1,n-1) + (k/2 * dx/(dy)) * T_old(2,n) + h1 * dx/2 * T_ambient +  h1 * dy/2 * T_ambient) / (k * dy/(2*dx)+ k * dx/(2*dy) + h1 * dx/2 + h1 * dy/2);

    % For Nodes (m,m) to (m,n) / down
    for j = 1 : n
        T_new(m, j) = T_down;
    end

    % For Nodes (1,2) to (1,n-1) / up
    for j = 2 : n-1
        T_new(1,j) = (k * dy/(2 * dx) * T_old(1,j+1) + k * dy/(2 * dx) * T_old(1,j-1) + (k * dx/dy) * T_old(2,j) +  h1 * dx * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dx);
    end

    % For Nodes (2,n) to (m-1,n) / right
    for i = 2 : m-1
        T_new(i,n) = (k * dx/(2 * dy) * (T_old(i-1,n) + T_old(i+1,n)) + (k * dy/dx) * T_old(i,n-1) +  h1 * dy * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dy);
    end

    % For Nodes (2,1) to (m-1,1) / left
    for i = 2 : m-1
        T_new(i,1) = ((k * dx/(2 * dy)) * (T_old(i-1,1) + T_old(i+1,1)) + (k * dy/dx) * T_old(i,2) +  h1 * dy * T_ambient) / (k * dy/(dx)+ k * dx/(dy) + h1 * dy);
    end

    % For Inner Nodes
    sum_inner_temp = 0; % Initialize sum of inner temperatures
    count_inner_nodes = 0; % Initialize counter for inner nodes

    for i = 2:m-1
        for j = 2:n-1
            X = (j-1) * dx; % m
            T_Air_cooling_old = ((T_Air_out_old - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
            T_new(i,j) = ((k * dx * dz / dy) * (T_old(i+1,j) + T_old(i-1,j)) + (k * dy * dz / dx) * (T_old(i,j+1) + T_old(i,j-1)) +  h1 * dx * dy * T_ambient + h2 * dx * dy * T_Air_cooling_old) / (2 * k * dy * dz / dx + 2 * k * dx * dz / dy + h1 * dx * dy + h2 * dx * dy);
            % Accumulate sum and count of inner temperatures
            sum_inner_temp = sum_inner_temp + T_new(i,j);
            count_inner_nodes = count_inner_nodes + 1;
        end
    end

    % Calculate average temperature of inner nodes
    T_avg_inner = sum_inner_temp / count_inner_nodes;

    % Calculating new exit temperature
    T_Air_out_new = (2 * A1 * h2 * T_avg_inner - A2 * u * Cp * T_Air_in) / (2 * A1 * h2 - A2 * u * Cp);

    % Calculating new air cooling temperature
    T_Air_cooling_new = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X

    % Calculation of Errors
    max_error = max(max(abs(T_new - T_old)));
    max_error_T_out = abs(T_Air_out_new - T_Air_out_old);
    max_error_T_Air_cooling = abs(T_Air_cooling_new - T_Air_cooling_old);

    Error1 = max_error;
    Error2 = max_error_T_out;
    Error3 = max_error_T_Air_cooling;

    T_old = T_new;
    T_Air_out_old = T_Air_out_new;
    T_Air_cooling_old = T_Air_cooling_new;
end


%% Plotting The Temperature Gradients

figure
x = 0:dx:0.06;
y = 0:dy:0.02;
colormap(jet);
surf(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Optimized Temperature Gradient')

figure
colormap(jet);
contourf(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Optimized Temperature Gradient')

figure
colormap(jet);
contour(x, y, T_new);
colorbar;
xlabel('Length (m)')
ylabel('Width (m)')
title('Optimized Temperature Gradient')

%% Plotting the Air Temperature Profile

X_air = 0:dx:0.06;
T_air_profile = ((T_Air_out_new - T_Air_in) / 0.06) * X_air + 25;

figure
plot(X_air, T_air_profile, 'LineWidth', 2);
xlabel('Length (m)');
ylabel('Air Temperature (°C)');
title('Optimized Air Temperature Profile along the Length');
grid on;

%% Calculate Heat Transfer Rate

% Initialize total heat transfer
total_heat_transfer = 0;

% For upper left node (1,1)
q1 = h1 * dx/2 * Z * (T_new(1,1) - T_ambient) + h1 * dy/2 * Z * (T_new(1,1) - T_ambient);
total_heat_transfer = total_heat_transfer + q1;

% For upper right node (1,n)
q2 = h1 * dx/2 * Z * (T_new(1,n) - T_ambient) + h1 * dy/2 * Z * (T_new(1,n) - T_ambient);
total_heat_transfer = total_heat_transfer + q2;

% For Nodes (1,2) to (1,n-1) / up
for j = 2 : n-1
    q3 = h1 * dx * dz * (T_new(1,j) - T_ambient);
    total_heat_transfer = total_heat_transfer + q3;
end

% For Nodes (2,n) to (m-1,n) / right
for i = 2 : m-1
    q4 = h1 * dx * dz * (T_new(i,n) - T_ambient);
    total_heat_transfer = total_heat_transfer + q4;
end

% For Nodes (2,1) to (m-1,1) / left
for i = 2 : m-1
    q5 = h1 * dx * dz * (T_new(i,1) - T_ambient);
    total_heat_transfer = total_heat_transfer + q5;
end

% For Inner Nodes
for i = 2:m-1
    for j = 2:n-1
        X = (j-1) * dx; % m
        T_Air_cooling = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
        q6 = h2 * dx * dy * (T_new(i,j) - T_Air_cooling) + h1 * dx * dy * (T_new(i,j) - T_ambient);
        total_heat_transfer = total_heat_transfer + q6;
    end
end



disp('-------------------------------------------');

%% 2. Calculating Temperature Distribution with Implicit Method

% Define parameters
X0 = 0.06;   % m
Y0 = 0.02;   % m
Z = 0.005;   % m
h1 = 10;     % W/(m^2°C)
h2 = 70;     % W/(m^2°C)
u = 5;       % m/s
A1 = 2 * 6 *  10^(-4); % m^2
A2 = 2 * 0.3 * 10^(-4); % m^2
A3 = 5 * 6 * 10^(-4); % m^2
A4 = 5 * 2 * 10^(-4); % m^2
Cp = 1.005;  % kJ/kg.K
k = 2;       % W/(m°C)
T_ambient = 25; % °C
T_down = 90; % °C
T_Air_in = 25; % °C
T_Air_out_old = 100; % initial guess for Exit Air

% Grid setup
n = input('Please enter the number of nodes in the x direction for implicit method: ');   % number of nodes in x axis  
m = input('Please enter the number of nodes in the y direction for implicit method: ');   % number of nodes in y axis
dx = X0 / (n - 1); % Grid spacing in x direction
dy = Y0 / (m - 1); % Grid spacing in y direction
dz = Z; % thickness

% Definition of T Matrices
T_old = T_ambient * ones(m, n);
T_new = T_ambient * ones(m, n);

% Calculation Error
Error = 1;
tolerance = 1e-6;
max_iterations = 1000;
iteration = 0;

while Error > tolerance && iteration < max_iterations
    iteration = iteration + 1;
    T_temp = T_new; % Store the current T_new to use in error calculation
    
    % Set up the matrix and vector for solving the implicit system
    A = zeros(m*n, m*n);
    b = zeros(m*n, 1); % b should be a vector, not a matrix

    % Fill A matrix and b vector
    for i = 1:m
        for j = 1:n
            index = (i - 1) * n + j;

            if i == 1 && j == 1 % Upper left node (1,1)
                A(index, index) = k * dy/(2 * dx) + k * dx/(2 * dy) + h1 * dx/2 + h1 * dy/2;
                b(index) = k/2 * dy/(dx) * T_old(i, j+1) + k/2 * dx/(dy) * T_old(i+1, j) + h1 * dx/2 * T_ambient + h1 * dy/2 * T_ambient;
            elseif i == 1 && j == n % Upper right node (1,n)
                A(index, index) = k * dy/(2 * dx) + k * dx/(2 * dy) + h1 * dx/2 + h1 * dy/2;
                b(index) = k/2 * dy/(dx) * T_old(i, j-1) + k/2 * dx/(dy) * T_old(i+1, j) + h1 * dx/2 * T_ambient + h1 * dy/2 * T_ambient;
            elseif i == m % Nodes (m,m) to (m,n) / down
                A(index, index) = 1;
                b(index) = T_down;
            elseif i == 1 && j > 1 && j < n % Nodes (1,2) to (1,n-1) / up
                A(index, index) = k * dy/(dx) + k * dx/(dy) + h1 * dx;
                b(index) = k * dy/(2 * dx) * T_old(i, j+1) + k * dy/(2 * dx) * T_old(i, j-1) + k * dx/(dy) * T_old(i+1, j) + h1 * dx * T_ambient;
            elseif i > 1 && i < m && j == n % Nodes (2,n) to (m-1,n) / right
                A(index, index) = k * dx/(2 * dy) + k * dy/(dx) + h1 * dy;
                b(index) = k * dx/(2 * dy) * (T_old(i-1, j) + T_old(i+1, j)) + k * dy/(dx) * T_old(i, j-1) + h1 * dy * T_ambient;
            elseif i > 1 && i < m && j == 1 % Nodes (2,1) to (m-1,1) / left
                A(index, index) = k * dx/(2 * dy) + k * dy/(dx) + h1 * dy;
                b(index) = k * dx/(2 * dy) * (T_old(i-1, j) + T_old(i+1, j)) + k * dy/(dx) * T_old(i, j+1) + h1 * dy * T_ambient;
            else % Inner nodes
                X = (j - 1) * dx; % m
                T_Air_cooling_old = ((T_Air_out_old - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
                A(index, index) = 2 * k * dy * dz / dx + 2 * k * dx * dz / dy + h1 * dx * dy + h2 * dx * dy;
                b(index) = k * dx * dz / dy * (T_old(i+1, j) + T_old(i-1, j)) + k * dy * dz / dx * (T_old(i, j+1) + T_old(i, j-1)) + h1 * dx * dy * T_ambient + h2 * dx * dy * T_Air_cooling_old;
            end
        end
    end

    % Solve the system of equations
    T_vector = A \ b;

    % Reshape T_vector back into T_new matrix
    T_new = reshape(T_vector, [m, n]);

    % Sum inner temperatures and count inner nodes
    sum_inner_temp = 0;
    count_inner_nodes = 0;
    for i = 2:m-1
        for j = 2:n-1
            sum_inner_temp = sum_inner_temp + T_new(i, j);
            count_inner_nodes = count_inner_nodes + 1;
        end
    end

    % Calculate average temperature of inner nodes
    T_avg_inner = sum_inner_temp / count_inner_nodes;

    % Calculating new exit temperature
    T_Air_out_new = (2 * A1 * h2 * T_avg_inner - A2 * u * Cp * T_Air_in) / (2 * A1 * h2 - A2 * u * Cp);

    % Calculating new air cooling temperature
    T_Air_cooling_new = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X

    % Calculate error
    Error = max(max(abs(T_new - T_temp)));
end

% Display the results
disp(['Exit air temperature: ', num2str(T_Air_out_new)]);

%% Calculate Heat Transfer Rate

% Initialize total heat transfer
total_heat_transfer = 0;

% For upper left node (1,1)
q1 = h1 * dx/2 * Z * (T_new(1,1) - T_ambient) + h1 * dy/2 * Z * (T_new(1,1) - T_ambient);
total_heat_transfer = total_heat_transfer + q1;

% For upper right node (1,n)
q2 = h1 * dx/2 * Z * (T_new(1,n) - T_ambient) + h1 * dy/2 * Z * (T_new(1,n) - T_ambient);
total_heat_transfer = total_heat_transfer + q2;

% For Nodes (1,2) to (1,n-1) / up
for j = 2 : n-1
    q3 = h1 * dx * dz * (T_new(1,j) - T_ambient);
    total_heat_transfer = total_heat_transfer + q3;
end

% For Nodes (2,n) to (m-1,n) / right
for i = 2 : m-1
    q4 = h1 * dx * dz * (T_new(i,n) - T_ambient);
    total_heat_transfer = total_heat_transfer + q4;
end

% For Nodes (2,1) to (m-1,1) / left
for i = 2 : m-1
    q5 = h1 * dx * dz * (T_new(i,1) - T_ambient);
    total_heat_transfer = total_heat_transfer + q5;
end

% For Inner Nodes
for i = 2:m-1
    for j = 2:n-1
        X = (j-1) * dx; % m
        T_Air_cooling = ((T_Air_out_new - T_Air_in) / 0.06) * X + 25; % Air temperature as a function of X
        q6 = h2 * dx * dy * (T_new(i,j) - T_Air_cooling) + h1 * dx * dy * (T_new(i,j) - T_ambient);
        total_heat_transfer = total_heat_transfer + q6;
    end
end

% Display total heat transfer rate
disp(['Total heat transfer: ', num2str(total_heat_transfer), ' W']);



