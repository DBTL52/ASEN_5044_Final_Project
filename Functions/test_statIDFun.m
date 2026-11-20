function test_statIDFun()
%test_statIDFun is a test of statIDFun. User needs to fill in expected
%   result AND x_vec below AND t_vec below

% Make expected result
expected = {1,[1;2],zeros(0, 1)};

% Make time vector that is aligned with the expected result
t_vec = [1;1;1];

% Make position vector that is aligned with the expected result
Y = @(X) sqrt(6678^2 - X^2);
x_vec = [[6678;Y(6678)],[6450;Y(6450)],[-6678;-Y(-6678)]];

% run test
bool = true;
for idx = 1:size(x_vec,2)
    stationIDvec = statIDFun(x_vec(1,idx),x_vec(2,idx),t_vec(idx));
    if ~isequal(stationIDvec, expected{idx})
        bool = false;
        warning("statIDFun failed for test " + string(idx))
    end
end

% Print result
if bool
    disp("statIDFun passed!")
    fprintf('\n')
end