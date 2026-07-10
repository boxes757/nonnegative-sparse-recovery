% Experiment settings
N = 1000;              % Signal dimension.
M_list = 200:40:840;   % Measurement numbers for Gaussian sparse signals.
% M_list = 200:40:1000; % Measurement numbers for binary sparse signals.
K = 128;               % Sparsity level.
iters = 100;            
loopmax = 500;    
sigma = 0.05;          % Use 0 for noiseless tests and 0.05 for noisy tests.

% Result arrays
accuracy_IHT = [];
accuracy_RHT = [];
accuracy_MBAT = [];
success_IHT = [];
success_RHT = [];
success_MBAT = [];
time_IHT = [];
time_RHT = [];
time_MBAT = [];
error_IHT = [];
error_RHT = [];
error_MBAT = [];

for k = 1:length(M_list)
    M = M_list(k);

    acc_IHT = 0;
    acc_RHT = 0;
    acc_MBAT = 0;
    suc_IHT = 0;
    suc_RHT = 0;
    suc_MBAT = 0;
    t_IHT = 0;
    t_RHT = 0;
    t_MBAT = 0;
    e_IHT = 0;
    e_RHT = 0;
    e_MBAT = 0;

    for i = 1:iters
        % Generate a non-negative K-sparse signal.
        x = zeros(N,1);
        idx = randperm(N);
        x(idx(1:K)) = abs(randn(K,1)); % Non-negative Gaussian signal.
%         x(idx(1:K)) = 1; % Binary non-negative signal.


        B = randn(M, N);
        for j = 1:N
            B(:,j) = B(:,j) / norm(B(:,j));
        end

        % Add Gaussian noise.
        v = sigma * randn(M,1);
        y = B * x + v;
        
        epsilon = (1e-5) * norm(y);

        % Run IHT.
        [theta1, ~, t1] = IHT(y, B, K, 0.33, loopmax, epsilon);

        % Run RHT.
        rho = 0.6-0.5*(K/M); % May also be set as a fixed constant.
        [theta2, ~, t2] = RHT(y, B, K,rho, loopmax, epsilon);
        
        % Run MBAT.
        alpha = 0.7 - 0.3*(M/N);
        beta = 0.1;
        [theta3, ~, t3] = MBAT(y, B, K, loopmax, alpha, beta, epsilon);

        % Support recovery evaluation.
        supp_x = find(x ~= 0);
        supp1 = find(theta1 ~= 0);
        supp2 = find(theta2 ~= 0);
        supp3 = find(theta3 ~= 0);

        acc_IHT = acc_IHT + length(intersect(supp_x, supp1)) / K;
        acc_RHT = acc_RHT + length(intersect(supp_x, supp2)) / K;
        acc_MBAT = acc_MBAT + length(intersect(supp_x, supp3)) / K;

        % Relative recovery error.
        rel_err1 = norm(theta1 - x) / norm(x);
        rel_err2 = norm(theta2 - x) / norm(x);
        rel_err3 = norm(theta3 - x) / norm(x);
        e_IHT = e_IHT + rel_err1;
        e_RHT = e_RHT + rel_err2;
        e_MBAT = e_MBAT + rel_err3;

        % Successful recovery test.
        eps = norm(v) / (norm(B*x));
        success_thres = 0.001 + 2 * eps;

        if rel_err1 < success_thres
            suc_IHT = suc_IHT + 1;
        end
        if rel_err2 < success_thres
            suc_RHT = suc_RHT + 1;
        end
        if rel_err3 < success_thres
            suc_MBAT = suc_MBAT + 1;
        end

        % Runtime accumulation.
        t_IHT = t_IHT + t1;
        t_RHT = t_RHT + t2;
        t_MBAT = t_MBAT + t3;
    end

    % Average over independent trials.
    accuracy_IHT = [accuracy_IHT, acc_IHT / iters];
    accuracy_RHT = [accuracy_RHT, acc_RHT / iters];
    accuracy_MBAT = [accuracy_MBAT, acc_MBAT / iters];
    success_IHT = [success_IHT, suc_IHT / iters];
    success_RHT = [success_RHT, suc_RHT / iters];
    success_MBAT = [success_MBAT, suc_MBAT / iters];
    error_IHT = [error_IHT, e_IHT / iters];
    error_RHT = [error_RHT, e_RHT / iters];
    error_MBAT = [error_MBAT, e_MBAT / iters];
    time_IHT = [time_IHT, t_IHT / iters];
    time_RHT = [time_RHT, t_RHT / iters];
    time_MBAT = [time_MBAT, t_MBAT / iters];
end

% Plot support recovery rate.
figure;
plot(M_list, accuracy_IHT, '--^r', 'LineWidth', 2); hold on;
plot(M_list, accuracy_RHT, '-pb', 'LineWidth', 2);
plot(M_list, accuracy_MBAT, '-o', 'LineWidth', 2, 'Color', [0.55, 0.27, 0.07]);
xlabel('Number of measurements M');
ylabel('Support Recovery Rate');
legend('IHT', 'RHT', 'MBAT', 'Location', 'best');
grid on;

% Plot relative error.
figure;
plot(M_list, error_IHT, '--^r', 'LineWidth', 2); hold on;
plot(M_list, error_RHT, '-pb', 'LineWidth', 2);
plot(M_list, error_MBAT, '-o', 'LineWidth', 2, 'Color', [0.55, 0.27, 0.07]);
xlabel('Number of measurements M');
ylabel('Relative $\ell_2$ Error', 'Interpreter', 'latex');
legend('IHT', 'RHT', 'MBAT', 'Location', 'best');
grid on;

% Plot probability of successful recovery.
figure;
plot(M_list, success_IHT, '--^r', 'LineWidth', 2); hold on;
plot(M_list, success_RHT, '-pb', 'LineWidth', 2);
plot(M_list, success_MBAT, '-o', 'LineWidth', 2, 'Color', [0.55, 0.27, 0.07]);
xlabel('Number of measurements M');
ylabel('Success Rate');
legend('IHT', 'RHT', 'MBAT', 'Location', 'best');
grid on;

% Plot average runtime.
figure;
plot(M_list, time_IHT, '--^r', 'LineWidth', 2); hold on;
plot(M_list, time_RHT, '-pb', 'LineWidth', 2);
plot(M_list, time_MBAT, '-o', 'LineWidth', 2, 'Color', [0.55, 0.27, 0.07]); 
xlabel('Number of measurements M');
ylabel('Average Time (s)');
legend('IHT', 'RHT', 'MBAT', 'Location', 'best');
grid on;

