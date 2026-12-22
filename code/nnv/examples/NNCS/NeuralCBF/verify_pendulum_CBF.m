%% Verify neural control barrier functions of an inverted pendulum
% x1' = x2, x2' = 9.8*sin(x1) + u. Run startup_nnv first.

f = @(x, u) [x(2); 9.8 * sin(x(1)) + u(1)];

%% 1. A trained KAN barrier certificate with its KAN controller
% The cubic version is verified. The piecewise linear one satisfies both sign
% conditions, but its derivative condition is refuted with a counterexample.
folder = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN', 'networks');
b = pi / 4;
for kind = {'cubic', 'pwl'}
    barrier = load_KAN_from_mat(fullfile(folder, ['pendulum_barrier_' kind{1} '.mat']), true);
    cbf = NeuralCBF(barrier, f, Box([-b; -b], [b; b]));
    cbf.Controller = load_KAN_from_mat( ...
        fullfile(folder, ['pendulum_controller_' kind{1} '.mat']), true);
    cbf.InputSet = Box(-14, 14);
    cbf.Initial = Box([-0.15; -0.15], [0.15; 0.15]);
    cbf.Unsafe = {Box([0.7; -b], [b; b]), Box([-b; -b], [-0.7; b]), ...
                  Box([-b; 0.7], [b; b]), Box([-b; -b], [b; -0.7])};
    cbf.SafeWhen = 'nonpositive';      % B <= 0 is the safe side here
    cbf.Alpha = [];                    % condition on the boundary only
    r = cbf.verify();
    fprintf('--- %s KAN barrier and controller\n%s\n\n', kind{1}, r.summary);
end

%% 2. A tanh network as control barrier function
b = 0.8;
cbf = NeuralCBF(load_barrier('pendulum_tanh'), f, Box([-b; -b], [b; b]));
cbf.InputSet = Box(-14, 14);
cbf.Initial = Box([-0.05; -0.05], [0.05; 0.05]);
cbf.Unsafe = {Box([0.72; -b], [b; b]), Box([-b; -b], [-0.72; b]), ...
              Box([-b; 0.72], [b; b]), Box([-b; -b], [b; -0.72])};
r = cbf.verify();                      % is there an admissible input everywhere?
fprintf('--- tanh barrier, best admissible input\n%s\n\n', r.summary);

cbf.Controller = @(x) -20.0976 * x(1) - 7.0849 * x(2);
r = cbf.verify();                      % does this controller work?
fprintf('--- tanh barrier, linear controller\n%s\n', r.summary);
