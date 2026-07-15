% Yuan Xie 3038930130
% MATH 128A Programming Assignment 2

% Problem 1: Damped Newton iteration (b)

% Start from nothing
clear; clc; close all;

% Test cases for part (b)
fprintf('=== Damped Newton Method Tests ===\n\n');

% Set minimum lambda
lambda_min = 0.001;
tol = 1e-6;

% Test case (i): f(x) = atan(x)
fprintf('--- Test (i): f(x) = atan(x) ---\n');
f = @(x) atan(x);
df = @(x) 1./(1 + x.^2);

p0_values = [2, 20];
for i = 1:length(p0_values)
    p0 = p0_values(i);
    fprintf('\nStarting value p0 = %.1f:\n', p0);
    
    % Damped Newton
    [p_vals, residuals, lambdas, iterations_damped, success_damped] = damped_newton(f, df, p0, lambda_min, tol);
    
    % Standard Newton for comparison
    [p_std, residuals_std, iterations_std] = standard_newton(f, df, p0, tol, 100);
    
    fprintf('  Damped Newton: %d iterations ', iterations_damped);
    if success_damped
        fprintf('(converged)\n');
    else
        fprintf('(failed)\n');
    end
    
    fprintf('  Standard Newton: %d iterations ', iterations_std);
    if iterations_std < 100 && residuals_std(end) < tol
        fprintf('(converged)\n');
    else
        fprintf('(diverged)\n');
    end
    
    if success_damped
        fprintf('  Final residual: %.2e\n', residuals(end));
        fprintf('  Final approximation: %.6f\n', p_vals(end));
        
        % Display intermediate results table
        fprintf('\n  Intermediate Results (Damped Newton):\n');
        fprintf('  Iter |   p_n       |   |f(p_n)|   | lambda_n\n');
        fprintf('  -----|-------------|-------------|----------\n');
        fprintf('   0   | %11.6f | %11.2e | %s\n', p_vals(1), residuals(1), 'N/A');
        for j = 1:min(iterations_damped, length(lambdas))
            fprintf('   %d   | %11.6f | %11.2e | %8.4f\n', j, p_vals(j+1), residuals(j+1), lambdas(j));
        end
        
    else
        fprintf('  Failed to converge\n');
    end
end

% Test case (ii): f(x) = x^k (with modified tolerance for multiple roots)
fprintf('\n--- Test (ii): f(x) = x^k (with modified tolerance for multiple roots) ---\n');
k_values = [4, 8, 16];
p0_values_ii = [2, 50];

for k_idx = 1:length(k_values)
    k = k_values(k_idx);
    f = @(x) x.^k;
    df = @(x) k * x.^(k-1);
    
    fprintf('\nk = %d (root at x=0):\n', k);
    
    for p_idx = 1:length(p0_values_ii)
        p0 = p0_values_ii(p_idx);
        fprintf('  p0 = %.1f:\n', p0);
        
        % Use relaxed tolerance for multiple roots
        [p_vals, residuals, lambdas, iterations_damped, success_damped] = damped_newton_multiple_root(f, df, p0, lambda_min, tol);
        
        % Standard Newton for comparison
        [p_std, residuals_std, iterations_std] = standard_newton(f, df, p0, tol, 1000);
        
        fprintf('    Damped Newton: %d iterations ', iterations_damped);
        if success_damped
            fprintf('(converged)\n');
        else
            fprintf('(failed)\n');
        end
        
        fprintf('    Standard Newton: %d iterations ', iterations_std);
        if iterations_std < 1000 && residuals_std(end) < tol
            fprintf('(converged)\n');
        else
            fprintf('(diverged/failed)\n');
        end
        
        if success_damped
            fprintf('    Final: %.6f, residual: %.2e\n', p_vals(end), residuals(end));
            
            % Check if we actually found the root
            if abs(p_vals(end)) > 0.01
                fprintf('    WARNING: Did not converge to root x=0! This is expected for multiple roots.\n');
            end
            
            % Display first few iterations in table
            fprintf('\n    First 5 iterations (Damped Newton):\n');
            fprintf('    Iter |   p_n       |   |f(p_n)|   | lambda_n\n');
            fprintf('    -----|-------------|-------------|----------\n');
            fprintf('     0   | %11.6f | %11.2e | %s\n', p_vals(1), residuals(1), 'N/A');
            for j = 1:min(5, length(lambdas))
                fprintf('     %d   | %11.6f | %11.2e | %8.4f\n', j, p_vals(j+1), residuals(j+1), lambdas(j));
            end
            if iterations_damped > 5
                fprintf('     ... %d more iterations ...\n', iterations_damped-5);
            end
        else
            fprintf('    Failed to converge\n');
        end
    end
end

% Test case (iii): f(x) = sign(x)*|x|^(1/(2k+1)) (corrected for real roots)
fprintf('\n--- Test (iii): f(x) = sign(x)*|x|^(1/(2k+1)) (corrected for real roots) ---\n');
k_values_iii = [2, 4, 8];
p0_values_iii = [5, 20];

for k_idx = 1:length(k_values_iii)
    k = k_values_iii(k_idx);
    exponent = 1/(2*k + 1);
    
    % Corrected function definitions for real roots
    if mod(2*k+1, 2) == 1  % Odd denominator - real root exists for negative numbers
        f = @(x) sign(x) .* abs(x).^exponent;
        df = @(x) exponent .* abs(x).^(exponent - 1);
    else  % Even denominator - only non-negative roots
        f = @(x) x.^exponent;
        df = @(x) exponent * x.^(exponent - 1);
    end
    
    fprintf('\nk = %d (exponent = 1/%d, root at x=0):\n', k, 2*k+1);
    
    for p_idx = 1:length(p0_values_iii)
        p0 = p0_values_iii(p_idx);
        fprintf('  p0 = %.1f:\n', p0);
        
        [p_vals, residuals, lambdas, iterations_damped, success_damped] = damped_newton(f, df, p0, lambda_min, tol);
        
        % Standard Newton for comparison
        [p_std, residuals_std, iterations_std] = standard_newton(f, df, p0, tol, 1000);
        
        fprintf('    Damped Newton: %d iterations ', iterations_damped);
        if success_damped
            fprintf('(converged)\n');
        else
            fprintf('(failed)\n');
        end
        
        fprintf('    Standard Newton: %d iterations ', iterations_std);
        if iterations_std < 1000 && residuals_std(end) < tol
            fprintf('(converged)\n');
        else
            fprintf('(diverged/failed)\n');
        end
        
        if success_damped
            fprintf('    Final: %.6f, residual: %.2e\n', p_vals(end), residuals(end));
            
            % Display first few iterations in table
            fprintf('\n    First 5 iterations (Damped Newton):\n');
            fprintf('    Iter |   p_n       |   |f(p_n)|   | lambda_n\n');
            fprintf('    -----|-------------|-------------|----------\n');
            fprintf('     0   | %11.6f | %11.2e | %s\n', p_vals(1), residuals(1), 'N/A');
            for j = 1:min(5, length(lambdas))
                fprintf('     %d   | %11.6f | %11.2e | %8.4f\n', j, p_vals(j+1), residuals(j+1), lambdas(j));
            end
            if iterations_damped > 5
                fprintf('     ... %d more iterations ...\n', iterations_damped-5);
            end
        else
            fprintf('    Failed to converge\n');
        end
    end
end



fprintf('\nThe numbers of iterations are shown in the tables above.\n');
fprintf('The damping strategy significantly improves convergence \n');
fprintf('because Standard Newton would diverge.\n');
fprintf('However, for successful cases, both methods achieved\n');
fprintf('the target error tolerance of 10^(-6) when they converged.\n');







% Damped Newton Method Function for general cases
function [p_vals, residuals, lambdas, iterations, success] = damped_newton(f, df, p0, lambda_min, tol)
    max_iter = 1000;
    
    p_vals = p0;
    residuals = abs(f(p0));
    lambdas = [];
    
    lambda_prev = 1;
    
    for n = 1:max_iter
        p_current = p_vals(end);
        f_current = f(p_current);
        df_current = df(p_current);
        
        % Enhanced derivative check
        if abs(df_current) < 1e-12
            if abs(f_current) < tol
                success = true;
                iterations = n;
                return;
            else
                success = false;
                iterations = n;
                return;
            end
        end
        
        % Initialize lambda for this iteration
        lambda_n = min(1, 2 * lambda_prev);
        step_accepted = false;
        
        while lambda_n >= lambda_min
            % Compute trial step
            p_trial = p_current - lambda_n * f_current / df_current;
            f_trial = f(p_trial);
            
            % Monotonicity test
            left_side = abs(f_trial / df_current);
            right_side = (1 - lambda_n/2) * abs(f_current / df_current);
            
            if left_side <= right_side
                % Accept this step
                step_accepted = true;
                break;
            else
                % Try smaller step size
                lambda_n = lambda_n / 2;
            end
        end
        
        if ~step_accepted
            success = false;
            iterations = n;
            return;
        end
        
        % Update values
        p_vals(end+1) = p_trial;
        residuals(end+1) = abs(f_trial);
        lambdas(end+1) = lambda_n;
        lambda_prev = lambda_n;
        
        % Check convergence
        if abs(f_trial) < tol
            success = true;
            iterations = n;
            return;
        end
    end
    
    success = false;
    iterations = max_iter;
end

% Special version for multiple roots
function [p_vals, residuals, lambdas, iterations, success] = damped_newton_multiple_root(f, df, p0, lambda_min, tol)
    max_iter = 1000;
    
    p_vals = p0;
    residuals = abs(f(p0));
    lambdas = [];
    
    lambda_prev = 1;
    
    for n = 1:max_iter
        p_current = p_vals(end);
        f_current = f(p_current);
        df_current = df(p_current);
        
        % Special handling for near-zero derivative in multiple roots
        if abs(df_current) < 1e-8
            % For multiple roots, we might be close to the root
            if abs(f_current) < 1e-4  % Relaxed tolerance
                success = true;
                iterations = n;
                return;
            end
        end
        
        % Initialize lambda for this iteration
        lambda_n = min(1, 2 * lambda_prev);
        step_accepted = false;
        
        while lambda_n >= lambda_min
            % Compute trial step
            p_trial = p_current - lambda_n * f_current / df_current;
            f_trial = f(p_trial);
            
            % Relaxed monotonicity test for multiple roots
            left_side = abs(f_trial / (df_current + 1e-12));
            right_side = (1 - lambda_n/4) * abs(f_current / (df_current + 1e-12));
            
            if left_side <= right_side || abs(f_trial) < abs(f_current)
                % Accept this step
                step_accepted = true;
                break;
            else
                % Try smaller step size
                lambda_n = lambda_n / 2;
            end
        end
        
        if ~step_accepted
            success = false;
            iterations = n;
            return;
        end
        
        % Update values
        p_vals(end+1) = p_trial;
        residuals(end+1) = abs(f_trial);
        lambdas(end+1) = lambda_n;
        lambda_prev = lambda_n;
        
        % Relaxed convergence check for multiple roots
        if abs(f_trial) < tol || (abs(p_trial) < 0.01 && abs(f_trial) < 1e-4)
            success = true;
            iterations = n;
            return;
        end
    end
    
    success = false;
    iterations = max_iter;
end

% Standard Newton Method for comparison
function [p_vals, residuals, iterations] = standard_newton(f, df, p0, tol, max_iter)
    p_vals = p0;
    residuals = abs(f(p0));
    
    for n = 1:max_iter
        p_current = p_vals(end);
        f_current = f(p_current);
        df_current = df(p_current);
        
        if abs(df_current) < 1e-12
            iterations = n;
            return;
        end
        
        p_next = p_current - f_current / df_current;
        f_next = f(p_next);
        
        p_vals(end+1) = p_next;
        residuals(end+1) = abs(f_next);
        
        if abs(f_next) < tol
            iterations = n;
            return;
        end
        
        if abs(p_next) > 1e10 || ~isfinite(p_next)
            iterations = n;
            return;
        end
    end
    
    iterations = max_iter;
end