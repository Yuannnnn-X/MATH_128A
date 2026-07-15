% Yuan Xie 3038930130
% MATH 128A Programming Assignment 2

% Problem 1: Damped Newton iteration (a)

% Start from nothing
clear; clc; close all;

% Define f, df (derivative f), and parameters
f = @(x) atan(x);
df = @(x) 1./(1 + x.^2);
% Maximum tolerance
tol = 1e-6;
% Maximum number of iterations
% 20 is just right as I tried
% Other numbers are either too big or too small
nmax = 20;

% Run for two initial guesses
p0_values = [1.35, 1.45];

for k = 1:2
    p0 = p0_values(k);

    % call modified Newton's method
    [x_all, f_all, iter] = newton_1d(f, df, p0, tol, nmax);

    % Display results
    fprintf('\nCase %d: p0 = %.2f\n', k, p0);
    disp(' i        x_i             Absolute errors (Residuals)')
    for i = 1:length(x_all)
        fprintf('%2d   %12.5e     %12.5e\n', i-1, x_all(i), f_all(i));
    end

    % Plot f(x) and first 4 approximations
    x_plot = linspace(-2, 2, 400);
    figure(k);
    plot(x_plot, f(x_plot), 'LineWidth', 1.5); hold on;
    yline(0, '--k');
    num_points = min(5, length(x_all));
    plot(x_all(1:num_points), f(x_all(1:num_points)), 'ro-', 'LineWidth', 1.5);
    % set the basic information of the graphs
    title(sprintf('f(x) = arctan(x), Newton iterations (p_0 = %.2f)', p0));
    xlabel('x'); ylabel('f(x)');
    legend('f(x)', 'y=0', 'Iterates p0...p4');
    grid on;
end






% Function definition at the end of the file
% Modified Newton's method that records all intermediate approximations
% According to original MATH 128A newton_1d.m template
function [x_all, f_all, iter] = newton_1d(f, df, x0, tol, nmax)

if nargin<5
    nmax = 1000;
    if nargin<4
        tol = 10^(-8);
        if nargin<3
            x0=1;
            if nargin<2
                f = @(x)(x^2-2);
                df = @(x)(2*x);
            end
        end
    end
end

iter = 0; 
x = x0; 
err = tol + 1;

x_all = x0;
f_all = abs(f(x0));

% Almost the same as the bcourse template
while err > tol
    fxn = f(x);
    dfxn = df(x);
    iter = iter + 1;
    
    deltax = -fxn / dfxn;
    x = x + deltax;

    x_all(end+1) = x;
    f_all(end+1) = abs(f(x));

    err = norm(deltax);
    if iter > nmax
        error('Fails to converge within maximum number of iterations');
    end
end
return
end

% This is the double-checking result compute manually with a calculator.
% 1.35, -1.28409, 1.12412, -0.78587, 0.29155...
% 1.45, -1.55026, 1.84593, -2.88911, 8.67845...