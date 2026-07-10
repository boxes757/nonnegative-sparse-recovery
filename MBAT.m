function [x, loop, t] = MBAT(y, Phi, K, loopmax, alpha, beta, epsilon)
% Momentum-boosted adaptive thresholding for non-negative sparse recovery.
% Inputs:
%   y        : Measurement vector.
%   Phi      : Sensing matrix.
%   K        : Target sparsity level.
%   loopmax  : Maximum number of iterations.
%   alpha    : Gradient step size.
%   beta     : Heavy-ball momentum parameter.
%   epsilon  : Residual-norm stopping tolerance.
%
% Outputs:
%   x        : Recovered non-negative sparse signal.
%   loop     : Number of completed iterations.
%   t        : Runtime in seconds.

    start = clock;
    relu = @(x) max(0, x);

    [m, n] = size(Phi);
    x = zeros(n, 1);
    loop = 0;

    PhiTy = Phi' * y;
    x_prelist = zeros(n, 1);
    save_norm = [];

    while norm(y - Phi * x) > epsilon && loop < loopmax

        % Heavy-ball gradient step followed by the non-negative projection.
        if loop > 0
            x_prev = x_prelist(:, loop);
            grad = PhiTy - Phi' * (Phi * x);
            x = relu(x + alpha * grad + beta * (x - x_prev));
        else
            grad = PhiTy - Phi' * (Phi * x);
            x = relu(x + alpha * grad);
        end

        % Adaptive balance between protected large entries and soft shrinkage.
        [~, inds] = sort(abs(x), 'descend');
        temp = min(round((0.7 * m / n) * K + loop * 0.9), K);
        soft_thres = abs(x(inds(K + 1)));

        % Keep the first temp entries unchanged and shrink the remaining ones.
        for j = temp + 1 : n
            x(inds(j)) = sign(x(inds(j))) * max(abs(x(inds(j))) - soft_thres, 0);
        end

        % Store the current iterate and residual norm.
        x_prelist = [x_prelist, x];
        temp_norm = norm(y - Phi * x);
        save_norm = [save_norm, temp_norm];

        % Stop if the residual decreases too slowly after p reaches K.
        if loop >= 16 && temp >= K
            if (save_norm(loop) / save_norm(loop - 15))^(1/15) > 0.999
                break;
            end
        end

        loop = loop + 1;
    end

    t = etime(clock, start); 

end
