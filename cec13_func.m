function f = cec13_func(x, func_num)
% Simple implementation of basic benchmark functions for testing FFOA
% This replaces the compiled MEX file with basic MATLAB functions
% Input: x is D x N matrix (D dimensions, N solutions)
%        func_num is the function number (1-28, simplified to 1-7)

if nargin < 2
    func_num = 1;
end

% Map function numbers 1-28 to 1-7 (cycling through the test functions)
func_num = mod(func_num - 1, 7) + 1;

[D, N] = size(x);
f = zeros(1, N);

for i = 1:N
    xi = x(:, i);
    
    switch func_num
        case 1
            % Sphere function (unimodal)
            f(i) = sum(xi.^2);
            
        case 2
            % Elliptic function
            f(i) = sum((10^6).^((0:D-1)'/(D-1)) .* xi.^2);
            
        case 3
            % Rastrigin function (multimodal)
            f(i) = sum(xi.^2 - 10*cos(2*pi*xi) + 10);
            
        case 4
            % Rosenbrock function
            f(i) = sum(100*(xi(2:end) - xi(1:end-1).^2).^2 + (xi(1:end-1) - 1).^2);
            
        case 5
            % Ackley function
            f(i) = -20*exp(-0.2*sqrt(sum(xi.^2)/D)) - exp(sum(cos(2*pi*xi))/D) + 20 + exp(1);
            
        case 6
            % Schwefel function
            f(i) = 418.9829*D - sum(xi.*sin(sqrt(abs(xi))));
            
        case 7
            % Griewank function
            f(i) = sum(xi.^2)/4000 - prod(cos(xi./sqrt((1:D)'))) + 1;
    end
end

end
