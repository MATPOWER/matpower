function t_psse(quiet)
% t_psse - Tests for psse2mpc and related functions.

%   MATPOWER
%   Copyright (c) 2014-2024, Power Systems Engineering Research Center (PSERC)
%   by Ray Zimmerman, PSERC Cornell
%
%   This file is part of MATPOWER.
%   Covered by the 3-clause BSD License (see LICENSE file for details).
%   See https://matpower.org for more info.

if nargin < 1
    quiet = 0;
end

num_tests = 151;

t_begin(num_tests, quiet);

raw = 't_psse_case.raw';
case_n = 't_psse_case%d';
casefile = 't_case9_save2psse';
if quiet
    verbose = 0;
else
    verbose = 0;
end
if have_feature('octave')
    if have_feature('octave', 'vnum') >= 4
        file_in_path_warn_id = 'Octave:data-file-in-path';
    else
        file_in_path_warn_id = 'Octave:fopen-file-in-path';
    end
    s1 = warning('query', file_in_path_warn_id);
    warning('off', file_in_path_warn_id);
end

if ~have_feature('regexp_split')
    t_skip(num_tests, 'PSSE2MPC requires newer MATLAB/Octave with regexp split support');
else
    t = '[records, sections] = psse_read() : length(records)';
    [records, sections] = psse_read(raw, verbose);
    t_is(length(records), 11, 12, t);
    t = '[records, sections] = psse_read() : length(sections)';
    t_is(length(sections), 3, 12, t);

    expected = { ...
        {1, 'Line 1   ', 1.1, -0.1, 0.011, 1, 1.1, 'A', '', 'A'}, ...
        {2, 'Line, "2"', 2.2, -0.2, 0.022, 2, 2.2, 'B', '', 'B'}, ...
        {3, 'Line, ''3''', 3.3, -0.3, 0.033, 3, 3.3, 'C', '', 'C'}, ...
        {4, sprintf('Line\t4'), 4.4, -0.4, 0.044, 4, 4.4, 'D', '', 'D'}, ...
    };
    ec = { ...
        ', "comment 1"', ...
        'comment, ''2''', ...
        sprintf('''comment\t3'''), ...
        '//comment,4', ...
    };

    for i = 1:sections(2).last - sections(2).first + 1
        t = sprintf('psse_parse_line(str%d, template) : ', i);
        [d, c] = psse_parse_line(records{i+sections(2).first-1}, 'dsffgDFcsc');
        t_is(length(d), length(expected{i}), 12, [t 'length']);
        for k = 1:length(d)
            if isnumeric(expected{i}{k})
                t_is(d{k}, expected{i}{k}, 12, sprintf('%s col %d', t, k));
            elseif isempty(expected{i}{k})
                t_ok(isempty(d{k}), sprintf('%s col %d', t, k));
            else
                t_str_match(d{k}, expected{i}{k}, sprintf('%s col %d', t, k));
            end
        end
        t_str_match(c, ec{i}, sprintf('%s comment', t));
    end

    t = 'psse_parse_line : missing optional columns : ';
    [d, c] = psse_parse_line(records{1}, 'dsffgDFcscdfgcs');
    t_is(length(d), 15, 12, [t 'length']);
    t_ok(all(cellfun(@isempty, d(11:15))), [t 'all empty']);

    t = 'psse_parse_section : ';
    [d, w] = psse_parse_section({}, records, sections, 2, 0, 'test1', 'dsFfgDF.sc');
    t_ok(isstruct(d) && isfield(d, 'num') && isfield(d, 'txt'), [t 'struct']);
    t_is(size(d.num), [4 11], 12, [t 'size(num)']);
    t_is(size(d.txt), [4 11], 12, [t 'size(txt)']);
    for i = 1:size(d.num, 1)
        for k = 1:size(d.num, 2)-1
            if isnumeric(expected{i}{k})
                t_is(d.num(i,k), expected{i}{k}, 12, sprintf('%s num(%d,%d)', t, i, k));
                t_ok(isempty(d.txt{i,k}), sprintf('%s txt{%d,%d}', t, i, k));
            elseif isempty(expected{i}{k})
                t_ok(isnan(d.num(i,k)), sprintf('%s num(%d,%d)', t, i, k));
                t_ok(isempty(d.txt{i,k}), sprintf('%s txt{%d,%d}', t, i, k));
            else
                t_ok(isnan(d.num(i,k)), sprintf('%s num(%d,%d)', t, i, k));
                t_str_match(d.txt{i,k}, expected{i}{k}, sprintf('%s txt{%d,%d}', t, i, k));
            end
        end
    end

    t = 'psse2mpc(rawfile, casefile)';
    txt = 'MATPOWER 5.0 using PSSE2MPC on 11-Aug-2014';
    for k = 2:3
        fname = sprintf(case_n, k);
        rawname = sprintf('%s.raw', fname);
        casename = sprintf('%s.m', fname);
        tmpfname = sprintf('%s_%d', fname, fix(1e9*rand));
        tmpcasename = sprintf('%s.m', tmpfname);
        mpc = psse2mpc(rawname, tmpfname, 0);
        reps = {{'e-005', 'e-05', 0}, ...   %% needed on Windoze, who knows why?
                {tmpfname, fname, 0}, ...
                {upper(tmpfname), upper(fname), 0}, ...
                {'MATPOWER (.*) using PSSE2MPC on \d\d-...-\d\d\d\d', txt, 1}};
        t_file_match(tmpcasename, casename, sprintf('%s : %s', t, fname), reps, 1);
    end

    t = 'save2psse -> psse2mpc : ';
    mpc0 = loadcase(casefile);
    tmpfname = sprintf('t_save2psse_%d', fix(1e9*rand));
    tmpfname = save2psse(tmpfname, mpc0);
    mpc = psse2mpc(tmpfname, 0);
    t_is(mpc.bus, mpc0.bus, 12, [t 'bus']);
    t_is(mpc.branch, mpc0.branch, 12, [t 'branch']);
    t_is(mpc.gen, mpc0.gen, 12, [t 'gen']);
    t_is(mpc.dcline, mpc0.dcline, 4, [t 'dcline']);
    t_ok(isequal(mpc.bus_name, mpc0.bus_name), [t 'bus_name']);

    reps = { {'/ ..-...-.... ..:..:.. - MATPOWER ([^\n]*)', ...
              '/ 17-Jan-2019 15:30:41 - MATPOWER 7.0', 1} };
    t_file_match(tmpfname, [casefile '.raw'], 'save2psse: RAW file match', reps, 1);

    %% define named indices into data matrices
    [PQ, PV, REF, NONE, BUS_I, BUS_TYPE, PD, QD] = idx_bus;
    [GEN_BUS, PG, QG, QMAX, QMIN, VG, MBASE, GEN_STATUS, PMAX, PMIN] = idx_gen;
    mpc0 = loadcase('t_case9_save2psse');

    t = 'save2psse : load with PD = 0, QD ~= 0 : ';
    mpc1 = mpc0;
    mpc1.bus(5, [PD QD]) = [0 50];
    mpc = save_and_load(mpc1);
    t_is(mpc.bus(:, [PD QD]), mpc1.bus(:, [PD QD]), 12, [t 'PD, QD']);

    t = 'save2psse : dispatchable loads : ';
    %% gen 1: lagging, gen 2: leading, gen 3: offline
    dl = mpc0.gen([1; 1; 1], :);
    dl(:, [GEN_BUS PG QG QMAX QMIN GEN_STATUS PMAX PMIN]) = [
        5   -10 -3  0   -3  1   0   -10;
        6   -20 4   4   0   1   0   -20;
        8   0   0   0   -5  0   0   -30;
    ];
    mpc1 = mpc0;
    mpc1.gen = [dl; mpc0.gen([1; 2; 2; 3], :)];
    [mpc, rgen] = save_and_load(mpc1);
    ePQ = mpc0.bus(:, [PD QD]);
    ePQ(5, :) = ePQ(5, :) + [10 3];
    ePQ(6, :) = ePQ(6, :) + [20 -4];
    t_is(mpc.bus(:, [PD QD]), ePQ, 12, [t 'PD, QD']);
    t_is(rgen(:, 1), [1; 2; 2; 3], 12, [t 'generator buses']);
    t_is(rgen(:, 2), [1; 1; 2; 1], 12, [t 'generator IDs']);

    t = 'save2psse : wind generators : ';
    fuel = {'dl'; 'dl'; 'dl'; 'coal'; 'wind'; 'hydro'; 'wind'};
    type = {'DL'; 'DL'; 'DL'; 'ST'; 'WT'; 'HY'; 'W3'};
    [mpc, rgen] = save_and_load(mpc1);
    t_is(rgen(:, 27), [0; 0; 0; 0], 12, [t 'neither genfuel nor gentype']);
    mpc1.genfuel = fuel;
    [mpc, rgen] = save_and_load(mpc1);
    t_is(rgen(:, 27), [0; 1; 0; 1], 12, [t 'genfuel only']);
    mpc1.gentype = type;
    [mpc, rgen] = save_and_load(mpc1);
    t_is(rgen(:, 27), [0; 1; 0; 1], 12, [t 'genfuel and gentype']);
    mpc1 = rmfield(mpc1, 'genfuel');
    [mpc, rgen] = save_and_load(mpc1);
    t_is(rgen(:, 27), [0; 1; 0; 1], 12, [t 'gentype only']);
end

if have_feature('octave')
    warning(s1.state, file_in_path_warn_id);
end

t_end;


%%-----  save_and_load  -----
function [mpc, gen] = save_and_load(mpc)
%% save to RAW file and read back, optionally with the raw generator data
fname = save2psse(sprintf('t_save2psse_%d', fix(1e9*rand)), mpc);
if nargout > 1
    [records, sections] = psse_read(fname, 0);
    k = find(strcmp({sections.name}, 'GENERATOR'));
    recs = records(sections(k).first:sections(k).last);
    gen = cell2mat(cellfun(@(s)sscanf(s, '%g,')', recs(:), 'UniformOutput', 0));
end
mpc = psse2mpc(fname, 0);
delete(fname);
