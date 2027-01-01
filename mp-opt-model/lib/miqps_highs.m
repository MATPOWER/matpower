function [x, f, eflag, output, lambda] = miqps_highs(H, c, A, l, u, xmin, xmax, x0, vtype, opt)
% miqps_highs - Mixed Integer Linear Program Solver based on HiGHS.
% ::
%
%   [X, F, EXITFLAG, OUTPUT, LAMBDA] = ...
%       MIQPS_HIGHS(H, C, A, L, U, XMIN, XMAX, X0, VTYPE, OPT)
%   [X, F, EXITFLAG, OUTPUT, LAMBDA] = MIQPS_HIGHS(PROBLEM)
%   A wrapper function providing a standardized interface for using
%   HiGHS to solve the following MILP (mixed integer linear programming)
%   problem:
%
%       min C'*X
%        X
%
%   subject to
%
%       L <= A*X <= U       (linear constraints)
%       XMIN <= X <= XMAX   (variable bounds)
%
%   Inputs (all optional except H, C, A and L):
%       H : dummy matrix (possibly sparse) of quadratic cost coefficients
%           for QP problems, which HiGHS does not handle
%       C : vector of linear cost coefficients
%       A, L, U : define the optional linear constraints. Default
%           values for the elements of L and U are -Inf and Inf,
%           respectively.
%       XMIN, XMAX : optional lower and upper bounds on the
%           X variables, defaults are -Inf and Inf, respectively.
%       X0 : optional starting value of optimization vector X (NOT USED)
%       VTYPE : character string of length NX (number of elements in X),
%               or 1 (value applies to all variables in x),
%               allowed values are 'C' (continuous), 'B' (binary),
%               'I' (integer), 'S' (semi-continuous), or 'N' (semi-integer).
%       OPT : optional options structure with the following fields,
%           all of which are also optional (default values shown in
%           parentheses)
%           verbose (0) - controls level of progress output displayed
%               0 = no progress output
%               1 = some progress output
%               2 = verbose progress output
%           mip_gap ([]) - relative MIP gap tolerance, defaults to solver
%               options or solver default
%           mip_gap_abs ([]) - absolute MIP gap tolerance, defaults to solver
%               options or solver default
%           skip_prices (0) - flag that specifies whether or not to
%               skip the price computation stage, in which the problem
%               is re-solved for only the continuous variables, with all
%               others being constrained to their solved values
%           highs_opt - options struct for HiGHS (see
%               https://ergo-code.github.io/HiGHS/dev/options/definitions/),
%               values in verbose, mip_gap, and mip_gap_abs override these
%               options, unless highs_opt.output_flag is false, in the
%               case of verbose
%       PROBLEM : The inputs can alternatively be supplied in a single
%           PROBLEM struct with fields corresponding to the input arguments
%           described above: H, c, A, l, u, xmin, xmax, x0, vtype, opt
%
%   Outputs:
%       X : solution vector
%       F : final objective function value
%       EXITFLAG : exit flag
%           1 = optimal
%           0 = infeasible, unbounded, or otherwise (see
%               output.info.model_status_string for details)
%       OUTPUT : HiGHS info struct
%           (see HiGHS documentation for details)
%       LAMBDA : struct containing the Langrange and Kuhn-Tucker
%           multipliers on the constraints, with fields:
%           mu_l - lower (left-hand) limit on linear constraints
%           mu_u - upper (right-hand) limit on linear constraints
%           lower - lower bound on optimization variables
%           upper - upper bound on optimization variables
%
%   Calling syntax options:
%       [x, f, exitflag, output, lambda] = ...
%           miqps_highs(H, c, A, l, u, xmin, xmax, x0, vtype, opt)
%
%       x = miqps_highs(H, c, A, l, u)
%       x = miqps_highs(H, c, A, l, u, xmin, xmax)
%       x = miqps_highs(H, c, A, l, u, xmin, xmax, x0)
%       x = miqps_highs(H, c, A, l, u, xmin, xmax, x0, vtype)
%       x = miqps_highs(H, c, A, l, u, xmin, xmax, x0, vtype, opt)
%       x = miqps_highs(problem), where problem is a struct with fields:
%                       H, c, A, l, u, xmin, xmax, x0, vtype, opt
%                       all fields except 'c', 'A' and 'l' or 'u' are optional
%       x = miqps_highs(...)
%       [x, f] = miqps_highs(...)
%       [x, f, exitflag] = miqps_highs(...)
%       [x, f, exitflag, output] = miqps_highs(...)
%       [x, f, exitflag, output, lambda] = miqps_highs(...)
%
%   Example: (problem from https://v8doc.sas.com/sashtml/iml/chap8/sect12.htm)
%       H = [   1003.1  4.3     6.3     5.9;
%               4.3     2.2     2.1     3.9;
%               6.3     2.1     3.5     4.8;
%               5.9     3.9     4.8     10  ];
%       c = zeros(4,1);
%       A = [   1       1       1       1;
%               0.17    0.11    0.10    0.18    ];
%       l = [1; 0.10];
%       u = [1; Inf];
%       xmin = zeros(4,1);
%       x0 = [1; 0; 0; 1];
%       opt = struct('verbose', 2);
%       [x, f, s, out, lambda] = miqps_highs(H, c, A, l, u, xmin, [], x0, vtype, opt);
%
% See also miqps_master, callhighs.

%   MP-Opt-Model
%   Copyright (c) 2010-2026, Power Systems Engineering Research Center (PSERC)
%   by Ray Zimmerman, PSERC Cornell
%
%   This file is part of MP-Opt-Model.
%   Covered by the 3-clause BSD License (see LICENSE file for details).
%   See https://github.com/MATPOWER/mp-opt-model for more info.

%% check for HiGHS
% if ~have_feature('highs')
%     error('qps_highs: requires HiGHS (https://highs.dev)');
% end

%%----- input argument handling  -----
%% gather inputs
if nargin == 1 && isstruct(H)       %% problem struct
    p = H;
    if isfield(p, 'opt'),   opt = p.opt;    else,   opt = [];   end
    if isfield(p, 'vtype'), vtype = p.vtype;else,   vtype = []; end
    if isfield(p, 'x0'),    x0 = p.x0;      else,   x0 = [];    end
    if isfield(p, 'xmax'),  xmax = p.xmax;  else,   xmax = [];  end
    if isfield(p, 'xmin'),  xmin = p.xmin;  else,   xmin = [];  end
    if isfield(p, 'u'),     u = p.u;        else,   u = [];     end
    if isfield(p, 'l'),     l = p.l;        else,   l = [];     end
    if isfield(p, 'A'),     A = p.A;        else,   A = [];     end
    if isfield(p, 'c'),     c = p.c;        else,   c = [];     end
    if isfield(p, 'H'),     H = p.H;        else,   H = [];     end
else                                %% individual args
    if nargin < 10
        opt = [];
        if nargin < 9
            vtype = [];
            if nargin < 8
                x0 = [];
                if nargin < 7
                    xmax = [];
                    if nargin < 6
                        xmin = [];
                    end
                end
            end
        end
    end
end

%% define nx, set default values for missing optional inputs
if ~nnz(H)
    isLP = 1;   %% it's an LP
    if ~isempty(H)
        H = [];
    end
    if isempty(A) && isempty(xmin) && isempty(xmax)
        error('miqps_highs: LP problem must include constraints or variable bounds');
    else
        if ~isempty(A)
            nx = size(A, 2);
        elseif ~isempty(xmin)
            nx = length(xmin);
        else    % if ~isempty(xmax)
            nx = length(xmax);
        end
    end
else
    isLP = 0;   %% nope, it's a QP
    nx = size(H, 1);
end
if isempty(c)
    c = zeros(nx, 1);
end
if isempty(A) || (~isempty(A) && (isempty(l) || all(l == -Inf)) && ...
                                 (isempty(u) || all(u == Inf)))
    A = sparse(0,nx);           %% no limits => no linear constraints
end
nA = size(A, 1);                %% number of original linear constraints
if isempty(u)                   %% By default, linear inequalities are ...
    u = Inf(nA, 1);             %% ... unbounded above and ...
end
if isempty(l)
    l = -Inf(nA, 1);            %% ... unbounded below.
end
if isempty(xmin)                %% By default, optimization variables are ...
    xmin = -Inf(nx, 1);         %% ... unbounded below and ...
end
if isempty(xmax)
    xmax = Inf(nx, 1);          %% ... unbounded above.
end

%% default options
if ~isempty(opt) && isfield(opt, 'verbose') && ~isempty(opt.verbose)
    verbose = opt.verbose;
else
    verbose = 0;
end

%% handle variable types
if isempty(vtype) || isempty(find(vtype == 'B' | vtype == 'I' | ...
        vtype == 'S' | vtype == 'N', 1))
    mi = 0;
    integrality = [];
else
    mi = 1;
    %% check for (unsupported) MIQP
    if ~isLP
        error('miqps_highs: MIQP problems not supported.');
    end
    %% expand vtype to nx elements if necessary
    if length(vtype) == 1 && nx > 1
        vtype = char(vtype * ones(nx, 1));
    elseif size(vtype, 2) > 1   %% make sure it's a col vector
        vtype = vtype';
    end
    %% clip bounds on 'B' variables to [0, 1]
    k = find(vtype == 'B');
    if ~isempty(k)
        kk = find(xmax(k) > 1);
        xmax(k(kk)) = 1;
        kk = find(xmin(k) < 0);
        xmin(k(kk)) = 0;
    end
    %% form integrality input
    integrality = repmat("c", nx, 1);               %% continuous, default
    integrality(vtype == 'B' | vtype == 'I') = "i"; %% integer
    integrality(vtype == 'S') = "sc";               %% semi-continuous
    integrality(vtype == 'N') = "si";               %% semi-integer
end

%% ensure feasibility of x0
if ~isempty(x0)
    x0 = max(xmin, min(xmax, x0));
    if mi
        x0(vtype ~= 'C') = round(x0(vtype ~= 'C'));
    end
    if nnz(x0) == 0
        %% HiGHSMEX converts to sparse & HiGHS complains about all zeros
        x0 = [];
    end
end

%% set up options struct for HiGHS
output_flag_override = false;
if ~isempty(opt) && isfield(opt, 'highs_opt') && ~isempty(opt.highs_opt)
    highs_opt = highs_options(opt.highs_opt);
    if isfield(opt.highs_opt, 'output_flag')
        output_flag_override = true;
    end
else
    highs_opt = highs_options;
end
if ~output_flag_override
    if verbose > 1
        highs_opt.output_flag = true;
    else
        highs_opt.output_flag = false;
    end
end
if isfield(opt, 'mip_gap') && ~isempty(opt.mip_gap)
    highs_opt.mip_rel_gap = opt.mip_gap;
end
if isfield(opt, 'mip_gap_abs') && ~isempty(opt.mip_gap_abs)
    highs_opt.mip_abs_gap = opt.mip_gap_abs;
end

%% handle redirection of console output
if (~isfield(highs_opt, 'output_flag') || highs_opt.output_flag) && ...
        (~isfield(highs_opt, 'log_to_console') || highs_opt.log_to_console)
    %% HiGHS is writing to console ...
    if ~mp.logger.manager('write_to_console') ...   %% and active logger is NOT
        highs_opt.log_to_console = false;   %% disable HiGHS console output
    end
    if (~isfield(highs_opt, 'log_file') || strlength(highs_opt.log_file) == 0)
        %% HiGHS is not writing to a log file ...
        log_file_path = mp.logger.manager('path');
        if ~isempty(log_file_path)  %% but active logger IS
            %% redirect HiGHS output to log file too
            highs_opt.log_file = log_file_path;
        end
    end
end

highs_opt = highsoptset(highs_opt);

%% get solver type
if isfield(highs_opt, 'solver')
    if ~isLP && ~strcmp(solver, 'choose')
        error('qps_highs: solver = "%s" not supported for QP problems');
%        highs_opt.solver = "choose";
    end
    if mi && ~strcmp(solver, 'choose')
        error('qps_highs: solver = "%s" not supported for MILP problems');
%        highs_opt.solver = "choose";
    end
    solver = highs_opt.solver;
else
    solver = "choose";
end

%% solve model
if verbose
    vn = highsver;
    if isLP
        if mi
            lpqp = 'MILP';
        else
            lpqp = 'LP';
        end
    else
        lpqp = 'QP';
    end
    names = struct( ...
        'choose', 'default', ...
        'simplex', 'dual simplex', ...
        'ipm', 'interior point (auto)', ...
        'ipx', 'interior point (IPX)', ...
        'hipo', 'interior point (HiPO)', ...
        'pdlp', 'primal-dual hybrid gradient' );
    if ismember(solver, fieldnames(names))
        solver_name =  names.(solver);
    else
        solver_name = 'unknown';
    end
    mp_printf('HiGHS Version %s -- %s %s solver\n', vn, solver_name, lpqp);
end
[soln, info, opts, basis] = callhighs(c, A, l, u, xmin, xmax, H, integrality, highs_opt, [], x0);
if verbose
    mp_printf('HiGHS solution status: %s\n', info.model_status_string);
end

%% extract results
x = soln.col_value;
f = info.objective_function_value;
if info.valid && soln.value_valid && strcmp(info.model_status_string, 'Optimal')
    eflag = 1;
else
    switch info.model_status_string
        case 'Not Set'
            eflag = 0;
        case 'Load error'
            eflag = -1;
        case 'Model error'
            eflag = -2;
        case 'Presolve error'
            eflag = -3;
        case 'Solve error'
            eflag = -4;
        case 'Postsolve error'
            eflag = -5;
        case 'Empty'
            eflag = -6;
        case 'Memory limit reached'
            eflag = -7;
        case 'Optimal'
            eflag = 1;
        case 'Infeasible'
            eflag = -9;
        case 'Primal infeasible or unbounded'
            eflag = -10;
        case 'Unbounded'
            eflag = -11;
        case 'Bound on objective reached'
            eflag = -12;
        case 'Target for objective reached'
            eflag = -13;
        case 'Time limit reached'
            eflag = -14;
        case 'Iteration limit reached'
            eflag = -15;
        case 'Solution limit reached'
            eflag = -16;
        case 'Interrupted by user'
            eflag = -17;
        case 'Interrupted by HiGHS'
            eflag = -18;
        case 'Unknown'
            eflag = -19;
        otherwise
            eflag = -100;
    end
end
output = info;

%% separate duals into binding lower & upper bounds
if nA == 0      %% unconstrained
    mu_l = [];
    mu_u = [];
elseif soln.dual_valid
    mu_l =  soln.row_dual;
    mu_u = -soln.row_dual;
    mu_l(mu_l < 0) = 0;
    mu_u(mu_u < 0) = 0;
else
    mu_l = NaN(nA, 1);
    mu_u = NaN(nA, 1);
end

%% variable bounds
if soln.dual_valid
    lam_lower =  soln.col_dual;
    lam_upper = -soln.col_dual;
    lam_lower(lam_lower < 0) = 0;
    lam_upper(lam_upper < 0) = 0;
else
    lam_lower = NaN(nx, 1);
    lam_upper = NaN(nx, 1);
end

%% package lambdas
lambda = struct( ...
    'mu_l', mu_l, ...
    'mu_u', mu_u, ...
    'lower', lam_lower, ...
    'upper', lam_upper ...
);

if mi && isfield(output, 'mip_dual_bound')
   output.mip_gap_abs = abs(f - output.mip_dual_bound);
end
if mi && eflag == 1 && (~isfield(opt, 'skip_prices') || ~opt.skip_prices)
    k = find(vtype == 'I' | vtype == 'B' | vtype == 'N' | ...
                (vtype == 'S' & x == 0));
    if length(k) < nx   %% still have some free variables
        if verbose
            mp_printf('--- Integer stage complete, starting price computation stage ---\n');
        end

        x0 = x;
        x0(k) = round(x0(k));
        xmin(k) = x0(k);
        xmax(k) = x0(k);
        opt.highs_opt.solver = "simplex";   %% dual simplex

        [x_, f_, eflag_, output_, lambda] = qps_highs(H, c, A, l, u, xmin, xmax, x0, opt);
        if eflag ~= eflag_
            error('miqps_highs: EXITFLAG from price computation stage = %d', eflag_);
        end
        output.price_stage = output_;
        if f ~= f_ && isfield(output, 'mip_dual_bound')
            %% update gap
            output.mip_gap_original = output.mip_gap;
            output.mip_gap_abs = f_ - output.mip_dual_bound;
            output.mip_gap = abs(output.mip_gap_abs / f_);
        end
        x = x_;
        f = f_;
    end
end
