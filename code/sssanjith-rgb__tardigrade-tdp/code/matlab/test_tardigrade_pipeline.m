classdef test_tardigrade_pipeline < matlab.unittest.TestCase
% test_tardigrade_pipeline  Unit tests for the TDP pipeline.
% Run with: runtests('test_tardigrade_pipeline')
% Checks data integrity, numeric bounds, and ranking sanity.
% No internet needed: uses ../data/*.csv saved on 2026-11-30.

    methods (Test)
        %% Data loads with 21 proteins, lengths 100 to 500
        function testDataLoads(testCase)
            T = readtable('../data/tdp_proteins.csv','TextType','string');
            testCase.verifyEqual(height(T), 21);
            testCase.verifyTrue(all(T.length>100 & T.length<500));
            testCase.verifyTrue(all(~ismissing(T.sequence)));
        end
        function testPLDDTBounds(testCase)
            P = readtable('../data/alphafold_plddt.csv','TextType','string');
            testCase.verifyEqual(height(P), 21);
            testCase.verifyTrue(all(P.plddt_mean>0 & P.plddt_mean<=100));
        end
        %% Scores stay in their physical bounds
        function testScoresInRange(testCase)
            T = readtable('../data/tdp_proteins.csv','TextType','string');
            P = readtable('../data/alphafold_plddt.csv','TextType','string');
            [~, idx] = ismember(T.accession, P.accession);
            T.plddt = P.plddt_mean(idx);
            S = score_proteins(T);
            testCase.verifyTrue(all(S.disorder>=0 & S.disorder<=1));
            testCase.verifyTrue(all(S.ncpr>=-0.2 & S.ncpr<=0.2));
            testCase.verifyTrue(all(S.kd>-2 & S.kd<1));
            testCase.verifyTrue(all(S.cf_helix>0.8 & S.cf_helix<1.6));
            testCase.verifyTrue(all(S.composite>-3 & S.composite<3));
            testCase.verifyTrue(all(S.esm_proxy_sim>-1 & S.esm_proxy_sim<=1));
        end
        %% Top ranked protein is LEAM or CAHS, never SAHS on top
        function testRankingTopIsLEAMOrCAHS(testCase)
            % Top protein must be LEAM or CAHS in the verified Python
            % cross-check. SAHS must not top the disorder-driven ranking.
            T = readtable('../data/tdp_proteins.csv','TextType','string');
            P = readtable('../data/alphafold_plddt.csv','TextType','string');
            [~, idx] = ismember(T.accession, P.accession);
            T.plddt = P.plddt_mean(idx);
            S = score_proteins(T);
            [~, order] = sort(S.composite,'descend');
            testCase.verifyTrue(ismember(S.family(order(1)), {'LEAM','CAHS'}));
            testCase.verifyTrue(~strcmp(S.family(order(end)), 'CAHS'));
        end
        function testBootstrapPBounds(testCase)
            % Small bootstrap (100 nulls) just to check bounds and speed.
            T = readtable('../data/tdp_proteins.csv','TextType','string');
            P = readtable('../data/alphafold_plddt.csv','TextType','string');
            [~, idx] = ismember(T.accession, P.accession);
            T.plddt = P.plddt_mean(idx);
            S = score_proteins(T);
            p = bootstrap_null(T, S, 100);
            testCase.verifyTrue(all(p>0 & p<=1));
        end
        function testRankingsCSVExists(testCase)
            testCase.verifyTrue(isfile('../results/ranking_track_a.csv'));
            R = readtable('../results/ranking_track_a.csv','TextType','string');
            testCase.verifyEqual(height(R), 21);
            testCase.verifyTrue(all(diff(R.track_a_score)<=0));
            testCase.verifyTrue(all(R.p_shuffled>0 & R.p_shuffled<=1));
            testCase.verifyTrue(all(R.q_fdr>=0 & R.q_fdr<=1));
        end
        %% Track A score exists and stays in bounds
        function testTrackAScore(testCase)
            T = readtable('../data/tdp_proteins.csv','TextType','string');
            P = readtable('../data/alphafold_plddt.csv','TextType','string');
            [~, idx] = ismember(T.accession, P.accession);
            T.plddt = P.plddt_mean(idx);
            IDR = readtable('../data/processed/max_idr_stretch.csv','TextType','string');
            [~, idx2] = ismember(T.accession, IDR.accession);
            T.max_idr_stretch = IDR.max_idr_stretch(idx2);
            S = score_proteins(T);
            testCase.verifyTrue(all(isfinite(S.track_a_score)));
            testCase.verifyTrue(all(S.track_a_score>-3 & S.track_a_score<3));
            testCase.verifyTrue(all(isfinite(S.track_b_score)));
        end
        %% BH FDR q-values stay in bounds and above the raw p-values
        function testBHFDR(testCase)
            p = [0.001; 0.02; 0.05; 0.2; 0.9];
            q = bh_fdr(p);
            testCase.verifyTrue(all(q>=0 & q<=1));
            testCase.verifyTrue(all(q>=p));
            testCase.verifyEqual(q(5), 0.9, 'AbsTol', 1e-9);
        end
    end
end
