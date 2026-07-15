% Yuan Xie 3038930130
% MATH 128A Programming Assignment 2

% Problem 2: Fixed point, secant and Newton method (b)

% Start from nothing
clear; clc; close all;

% Parameters
rho_values = [0.0001, 0.05, 0.4, 0.6, 0.95, 0.9999];
tol = 1e-5;
nmax = 1000;
h0 = 1; % initial guess for fixed point and Newton
h1 = 1.1; % second initial guess for secant method

fprintf('Problem 2(b): Solving h^3 - 3h^2 + 4rho = 0\n');
fprintf('Termination tolerance: %.0e\n', tol);
fprintf('Initial guess h0 = %.1f\n\n', h0);

% Initialize results table
results = cell(length(rho_values)+1, 7);
results{1,1} = 'rho';
results{1,2} = 'True h*';
results{1,3} = 'FP Iter';
results{1,4} = 'Secant Iter';
results{1,5} = 'Newton Iter';
results{1,6} = 'FP Solution';
results{1,7} = 'All Methods Converge';

% Solve for each rho value
for i = 1:length(rho_values)
    rho = rho_values(i);
    
    fprintf('=== rho = %.4f ===\n', rho);
    
    % Define the function and its derivative for this rho
    f = @(h) h.^3 - 3*h.^2 + 4*rho;
    df = @(h) 3*h.^2 - 6*h;
    g = @(h) sqrt((h.^3 + 4*rho)/3); % fixed point iteration function
    
    % True solution (analytical or highly accurate numerical)
    true_h = fzero(f, [0, 2]); % highly accurate reference solution
    
    % Fixed Point Iteration
    [h_fp, iter_fp] = fixpoint_problem2(g, h0, tol, nmax);
    
    % Secant Method  
    [h_sec, iter_sec] = secant_problem2(f, h0, h1, tol, nmax);
    
    % Newton's Method
    [h_newt, iter_newt] = newton_problem2(f, df, h0, tol, nmax);
    
    % Check if all methods converged to the same solution
    solutions = [h_fp, h_sec, h_newt];
    converge_check = all(abs(solutions - true_h) < 1e-3);
    
    % Store results - ensure iteration counts are integers
    results{i+1,1} = rho;
    results{i+1,2} = true_h;
    results{i+1,3} = iter_fp;
    results{i+1,4} = iter_sec;
    results{i+1,5} = iter_newt;
    results{i+1,6} = h_fp;
    results{i+1,7} = converge_check;
    
    % Display results for this rho
    fprintf('True solution: h* = %.6f\n', true_h);
    fprintf('Fixed Point:   h = %.6f (iter = %d)\n', h_fp, iter_fp);
    fprintf('Secant:        h = %.6f (iter = %d)\n', h_sec, iter_sec);
    fprintf('Newton:        h = %.6f (iter = %d)\n', h_newt, iter_newt);
end



% FUNCTION DEFINITIONS 
function [x, iter] = newton_problem2(f, df, x0, tol, nmax)
% Newton's method for Problem 2
% Input: f, df = function and derivative, x0 = initial guess
%        tol = tolerance, nmax = max iterations
% Output: x = root approximation, iter = iterations used

    iter = 0;
    x = x0;
    err = tol + 1;
    
    while err > tol
        fxn = f(x);
        dfxn = df(x);
        
        if abs(dfxn) < 1e-12
            warning('Derivative too small, Newton method may fail');
            break;
        end
        
        deltax = -fxn / dfxn;
        x = x + deltax;
        err = abs(deltax);
        
        iter = iter + 1;
        if iter > nmax
            warning('Newton: Max iterations reached');
            break;
        end
    end
end

function [pk, iter] = fixpoint_problem2(G, p0, tol, nmax)
% Fixed-point method for Problem 2
% Input: G = iteration function, p0 = initial guess
%        tol = tolerance, nmax = max iterations
% Output: pk = final approximation, iter = iterations used

    p = p0;
    iter = 0;
    err = tol + 1;
    
    while (err >= tol) && (iter < nmax)
        p_new = G(p);
        err = abs(p_new - p);
        p = p_new;
        iter = iter + 1;
    end
    
    pk = p;
    
    if iter == nmax
        warning('Fixed Point: Max iterations reached');
    end
end

function [p, iter] = secant_problem2(f, p0, p1, tol, nmax)
% Secant method for Problem 2
% Input: f = function, p0, p1 = two initial guesses
%        tol = tolerance, nmax = max iterations
% Output: p = root approximation, iter = iterations used

    iter = 1;
    q0 = f(p0);
    q1 = f(p1);
    err = tol + 1;
    
    while err > tol
        if abs(q1 - q0) < 1e-12
            warning('Secant: Small denominator, method may fail');
            break;
        end
        
        p = p1 - q1 * (p1 - p0) / (q1 - q0);
        err = abs(p - p1);
        
        % Update for next iteration
        p0 = p1;
        q0 = q1;
        p1 = p;
        q1 = f(p);
        
        iter = iter + 1;
        if iter > nmax
            warning('Secant: Max iterations reached');
            break;
        end
    end
end
