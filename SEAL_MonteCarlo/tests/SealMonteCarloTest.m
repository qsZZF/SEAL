classdef SealMonteCarloTest < matlab.unittest.TestCase
    % Behavioral checks for simulation, solver dispatch, scoring and replay.
    properties
        cfg
    end
    methods (TestMethodSetup)
        function setup(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            options = seal_mc_default_config();
            out = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            options.outputDir = out.Folder;
            options.scenarios = struct('nPatch',1,'snrDb',0,'patchAreaMm2',600, ...
                'waveformType',{{'erp'}},'noiseType',{{'white'}});
            options.numIterations = 1;
            options.algorithms = {'MNE','sLORETA'};
            options.metrics.emd.enabled = false;
            tc.cfg = options;
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(options.paths.algorithmRoot,'MinimumL2Norm')));
            state = rng;
            tc.addTeardown(@() rng(state));
        end
    end
    methods (Test)
        function mneMatchesDirectCall(tc)
            g = [1 0 .5; 0 1 -.2]; y = [1 2 3; 3 1 -1];
            x = seal_mc_run_algorithm('MNE',y,g,eye(2),struct('Vertices',zeros(3,3)),tc.cfg);
            ref = seal_MNE(y,g,'RegularizationParameter',.1,'NoiseCovariance',eye(2),'NumOrientations',1);
            tc.verifyEqual(x,ref,'AbsTol',1e-12);
        end
        function fixedSeedRepeats(tc)
            c = struct('Vertices',.02*eye(3),'Faces',[1 2 3],'VertConn',sparse(ones(3)-eye(3)));
            s = struct('nPatch',1,'snrDb',5,'patchAreaMm2',12,'waveformType','erp','noiseType','white');
            inputs = {tc.cfg,s,1,1234,c,eye(3),-.2:.005:.8};
            a = seal_mc_run_trial(inputs{:});
            b = seal_mc_run_trial(inputs{:});
            tc.verifyEqual(a.source,b.source);
            tc.verifyEqual(a.sensor,b.sensor);
            tc.verifyEqual(a.cleanSensor+a.sensorNoise,a.sensor);
            tc.verifyEqual(a.metadata.realized_sensor_snr_reference_db,5,'AbsTol',1e-9);
        end
        function dleUsesSeedAndMillimetres(tc)
            c = struct('Vertices',[(0:4)'/100 zeros(5,2)]);
            y = [0;1;1;1;0]*[1 -1]; x = [0;0;1;0;0]*[1 -1];
            r = seal_mc_evaluate_estimate(struct,x,y,{[2 3 4]},2,c,tc.cfg);
            tc.verifyEqual(r.MeanDLE,10,'AbsTol',1e-10);
            tc.verifyEqual(r.SD,0,'AbsTol',1e-10);
        end
        function physicalUnitsAreScaleIndependent(tc)
            c = struct('Vertices',[(0:4)'/100 zeros(5,2)]);
            y = [0;1;1;1;0]*[1 -1]*1e-12;
            r = seal_mc_evaluate_estimate(struct,y,y,{[2 3 4]},3,c,tc.cfg);
            tc.verifyEqual([r.CorrAll r.F1 r.PR_AUC r.SD],[1 1 1 0],'AbsTol',1e-10);
        end
        function pairedSnrAndGridOrder(tc)
            c = tc.cfg;
            c.scenarios.snrDb = [0 10];
            a = seal_mc_run_trial(c,1,1);
            b = seal_mc_run_trial(c,2,1);
            c.scenarios.snrDb = [10 0];
            again = seal_mc_run_trial(c,2,1);
            tc.verifyEqual(again.sensor,a.sensor);
            tc.verifyEqual(b.source,a.source);
            tc.verifyEqual(sqrt(10)*b.sensorNoise,a.sensorNoise,'AbsTol',1e-10);
            tc.verifyEqual([a.metadata.realized_sensor_snr_db b.metadata.realized_sensor_snr_db],[0 10],'AbsTol',1e-10);
            tc.verifyEqual(a.cleanSensor,a.leadfield*a.source,'AbsTol',1e-10);
            next = seal_mc_run_trial(c,2,2);
            tc.verifyNotEqual(next.sensor,again.sensor);
        end
        function patchesAreDisjointAndCentered(tc)
            c = tc.cfg;
            c.scenarios.nPatch = 2;
            c.scenarios.patchAreaMm2 = 1200;
            t = seal_mc_run_trial(c,1,1);
            tc.verifyEmpty(intersect(t.activeIndices{:}));
            power = sum(t.source.^2,2);
            [~,a] = max(power(t.activeIndices{1}));
            [~,b] = max(power(t.activeIndices{2}));
            tc.verifyEqual([t.activeIndices{1}(a) t.activeIndices{2}(b)],t.seedVertices);
            tc.verifyGreaterThanOrEqual(t.metadata.actual_area_mm2,[1200 1200]);
            row = seal_mc_evaluate_estimate(struct(),t.source,t.source, ...
                t.activeIndices,t.seedVertices,t.cortex,c);
            tc.verifyEqual([row.MeanDLE row.SD row.TopTrueAreaDice row.AveragePrecision], ...
                [0 0 1 1],'AbsTol',1e-9);
            tc.verifyEqual(row.DLEEvaluatedSourceCount,2);
        end
        function replayAndAlgorithmOrdering(tc)
            c = tc.cfg;
            orig = rng; before = path;
            r = run_seal_monte_carlo(c);
            c.algorithms = fliplr(c.algorithms);
            s = run_seal_monte_carlo(c);
            tc.verifyNotEqual(r.runDir,s.runDir);
            tc.verifyEqual(rng,orig);
            tc.verifyEqual(path,before);
            tc.verifyEqual(r.metrics.status,["ok";"ok"]);
            tc.verifyEqual(r.metrics.MeanDLE,flipud(s.metrics.MeanDLE));
            tc.verifyEqual(r.metrics.AveragePrecision,flipud(s.metrics.AveragePrecision),'AbsTol',1e-12);
            a = seal_mc_replay_trial(r.runDir,struct('scenario_id',1,'iteration',1));
            b = seal_mc_run_trial(c,1,1);
            tc.verifyEqual(a.sensor,b.sensor);
            tc.verifyEqual(a.source,b.source);
            tc.verifyEqual(a.activeIndices,b.activeIndices);
            [row,x] = seal_mc_solve_trial(a,'MNE');
            tc.verifyEqual(row.status,"ok");
            tc.verifySize(x,size(a.source));
            tc.verifyEqual(row.MeanDLE,r.metrics.MeanDLE(1));
            tc.verifyTrue(contains(row.solver_file,"SEAL_Validated_SourceImaging_20261211"));
        end
        function generationOnlyUsesFrozenModel(tc)
            c = tc.cfg;
            c.storageMode = 'snapshot';
            c.algorithms = {};
            c.paths.algorithmRoot = fullfile(c.outputDir,'unavailable');
            r = run_seal_monte_carlo(c);
            tc.verifyEmpty(r.metrics);
            tc.verifyEqual(height(r.metadata),1);
            r.cfg.paths.gainFile = 'missing-gain.mat';
            r.cfg.paths.cortexFile = 'missing-cortex.mat';
            t = seal_mc_replay_trial(r,1);
            original = seal_mc_run_trial(c,1,1);
            tc.verifyEqual(t.sensor,original.sensor);
            tc.verifyError(@()seal_mc_replay_trial(r,struct('scenario_id',100,'iteration',4)), ...
                'seal_mc:Selector');
        end
        function failuresStayInDenominator(tc)
            c = tc.cfg;
            c.scenarios.nPatch = [1 325];
            c.algorithms = {'MNE','missing_solver'};
            r = run_seal_monte_carlo(c);
            tc.verifyEqual(r.metrics.status,["ok";"failed";"failed";"failed"]);
            tc.verifyEqual(r.metrics.failed_stage,["";"solver";"generation";"generation"]);
            tc.verifyEqual(sum(r.summary.n_failed),3);
            tc.verifyEqual(sum(r.summary.n_total),4);
            tc.verifyError(@()seal_mc_replay_trial(r,2),'seal_mc:GenerationFailed');
        end
        function zeroEstimateAndSelection(tc)
            c = tc.cfg;
            t = seal_mc_run_trial(c,1,1);
            c.metrics.metricsToCompute = {'MeanDLE','TopTrueAreaDice','F1'};
            r = seal_mc_evaluate_estimate(struct(),zeros(size(t.source)),t.source, ...
                t.activeIndices,t.seedVertices,t.cortex,c);
            tc.verifyTrue(all(isnan([r.MeanDLE r.CorrAll r.PR_AUC r.SD])));
            tc.verifyEqual([r.DLEEvaluatedSourceCount r.F1 r.TopTrueAreaDice],[0 0 0]);
        end
        function overridesAndConvergence(tc)
            c = tc.cfg;
            c.algorithmOptions.ByAlgorithm.VSSI_GGD.MaxOuterIterations = 1;
            c.algorithmOptions.ByAlgorithm.VSSI_GGD.MaxADMMIterations = 4;
            t = seal_mc_run_trial(c,1,1);
            [r,x] = seal_mc_solve_trial(t,'VSSI-GGD');
            tc.verifyEqual(r.status,"ok");
            tc.verifyEqual(r.iterations,1);
            tc.verifyEqual(r.converged,0);
            tc.verifySize(x,size(t.source));
        end
        function whiteNoiseScaling(tc)
            c = tc.cfg;
            c.algorithmOptions.UseNoiseWhitening = true;
            t = seal_mc_run_trial(c,1,1);
            y=t.sensor; g=t.leadfield; cov=t.noiseCovariance;
            a = seal_mc_run_algorithm('MNE',y,g,cov,t.cortex,c);
            b = seal_mc_run_algorithm('MNE',1e-12*y,1e-12*g,1e-24*cov,t.cortex,c);
            tc.verifyLessThan(norm(a-b,'fro')/norm(a,'fro'),1e-8);
        end
        function oneMissingSourceIsCounted(tc)
            c = tc.cfg;
            c.metrics.metricsToCompute = {'DLE'};
            grid = struct('Vertices',[(0:4)' zeros(5,2)],'CoordinateScaleToMm',1);
            y = [1;0;0;0;1]; x = [0;1;0;0;0];
            r = seal_mc_evaluate_estimate(struct(),x,y,{1,5},[1 5],grid,c);
            tc.verifyEqual([r.MeanDLE r.DLEEvaluatedSourceCount],[1 1]);
            tc.verifyTrue(isnan(r.SD) && isnan(r.MSE));
        end
        function invalidEvaluationIsRecorded(tc)
            c = tc.cfg;
            c.metrics.metricsToCompute = {'InvalidMetric'};
            t = seal_mc_run_trial(c,1,1);
            row = seal_mc_solve_trial(t,'MNE');
            tc.verifyEqual([row.status row.failed_stage],["failed" "evaluation"]);
            tc.verifyNotEmpty(char(row.error_message));
            tc.verifyTrue(isnan(row.MeanDLE));
        end
        function emdUsesMillimetres(tc)
            c = tc.cfg;
            c.metrics.metricsToCompute = {'EMD'};
            c.metrics.emd.enabled = true;
            grid = struct('Vertices',[(0:201)'/1000 zeros(202,2)]);
            y = zeros(202,1); y(1)=1; x = circshift(y,10);
            r = seal_mc_evaluate_estimate(struct(),x,y,1,1,grid,c);
            tc.verifyEqual([r.EMD r.EMD_true_mass r.EMD_estimated_mass],[10 1 1],'AbsTol',1e-9);
            tc.verifyTrue(isnan(r.MeanDLE));
        end
        function summarySeparatesFailuresFromStopping(tc)
            data = table(["ok";"ok";"empty";"failed"],[1;0;NaN;NaN], ...
                [10;20;NaN;999],'VariableNames',{'status','converged','MeanDLE'});
            s = seal_mc_summarize_results(data);
            tc.verifyEqual([s.n_total s.n_ok s.n_failed s.n_empty],[4 2 1 1]);
            tc.verifyEqual([s.MeanDLE_mean s.n_converged s.n_not_converged],[15 1 1]);
        end
        function planOnlyThenFreshEvaluation(tc)
            c = tc.cfg;
            file = seal_mc_create_plan(c);
            tc.verifyEqual(numel(dir(fullfile(fileparts(file),'*.mat'))),1);
            d = load(file);
            tc.verifyEqual(fieldnames(d),{'recipe'});
            tc.verifyFalse(any(isfield(d.recipe,{'Y','S','rois','L','model','noise','metrics','algorithmOptions'})));
            t = seal_mc_replay_trial(file,1);
            expected = seal_mc_run_trial(c,1,1);
            tc.verifyEqual(t.sensor,expected.sensor);
            tc.verifyEqual(t.source,expected.source);
            out = seal_mc_validate(file,c);
            tc.verifyFalse(isfile(fullfile(out.runDir,'model.mat')));
            tc.verifyFalse(any(ismember({'rois','generator_metadata','active_indices'},out.metadata.Properties.VariableNames)));
            tc.verifyEqual(out.metrics.status,["ok";"ok"]);
            checked = seal_mc_validate(out.runDir);
            tc.verifyEqual(checked.validation.matchingTrials,1);
            tc.verifyEqual(checked.validation.matchingRows,2);
            tc.verifyNotEqual(out.runDir,checked.runDir);
        end
        function refusesModelDrift(tc)
            c = tc.cfg;
            file = fullfile(c.outputDir,'model.mat');
            copyfile(c.paths.gainFile,file);
            c.paths.gainFile = file; c.paths.cortexFile = file;
            plan = seal_mc_create_plan(c);
            bad = 1; save(file,'bad','-append');
            tc.verifyError(@()seal_mc_validate(plan,c),'seal_mc:ModelChanged');
        end
        function refusesEditedRecipe(tc)
            file = seal_mc_create_plan(tc.cfg);
            saved = load(file); recipe = saved.recipe;
            recipe.randomSeed = recipe.randomSeed+1;
            save(file,'recipe');
            tc.verifyError(@()seal_mc_replay_trial(file,1),'seal_mc:InvalidPlan');
        end
        function independentTrialStreams(tc)
            a = seal_mc_run_trial(tc.cfg,1,1);
            b = seal_mc_run_trial(tc.cfg,1,2);
            tc.verifyEmpty(intersect(a.seed+(0:5),b.seed+(0:5)));
        end
        function fixedBemMatchesCorrectedCase(tc)
            c = seal_mc_default_config('bem8');
            c.outputDir = tc.cfg.outputDir;
            c.scenarios.caseIndices = 7;
            file = seal_mc_create_plan(c);
            t = seal_mc_replay_trial(file,1);
            % Reference norms from the corrected benchmark, independent of a cases.mat cache.
            tc.verifyEqual(norm(t.sensor,'fro'),5.390423234972278e-6,'RelTol',1e-10);
            tc.verifyEqual(norm(t.source,'fro'),8.955245438843063e-9,'RelTol',1e-10);
            tc.verifyEqual(t.seed,20261412);
            tc.verifyEqual(t.activeIndices{1}(:),[51;106;107;108;109]);
            tc.verifyGreaterThan(norm(t.source(108,:)),norm(t.source(51,:)));
            tc.verifyEqual(t.metadata.case_id,'bem_07');
            tc.verifyEqual(t.seedVertices,[108 178]);
            [row,x] = seal_mc_solve_trial(t,'MNE');
            tc.verifyEqual(row.status,"ok");
            tc.verifySize(x,size(t.source));
        end
        function fixedSphereKeepsCaseNumber(tc)
            c = seal_mc_default_config('sphere16');
            c.scenarios.caseIndices = [5 16];
            t = seal_mc_run_trial(c,2,1);
            tc.verifyEqual(norm(t.sensor,'fro'),3.10681716172076e-5,'RelTol',1e-10);
            tc.verifyEqual(norm(t.source,'fro'),2.3968324467005296e-8,'RelTol',1e-10);
            tc.verifyEqual(t.seed,20261407);
            tc.verifyEqual(t.seedVertices,[262 183]);
            tc.verifyEqual(t.metadata.case_id,'case_16');
        end
        function metricTamperingIsDetected(tc)
            baseline = run_seal_monte_carlo(tc.cfg);
            metrics = baseline.metrics;
            metrics.MeanDLE(1) = metrics.MeanDLE(1)+1;
            save(fullfile(baseline.runDir,'metrics.mat'),'metrics');
            check = seal_mc_validate(baseline);
            tc.verifyEqual(check.validation.status,"metric_mismatch");
            tc.verifyEqual(check.validation.matchingRows,1);
        end
        function detectsTrialDrift(tc)
            baseline = run_seal_monte_carlo(tc.cfg);
            baseline.metadata.data_sha256(1) = "changed";
            tc.verifyError(@()seal_mc_replay_trial(baseline,1),'seal_mc:ReplayMismatch');
        end
        function alternateAlgorithmsReuseInputs(tc)
            run = run_seal_monte_carlo(tc.cfg);
            fresh = seal_mc_validate(run.runDir,{'MNE','FOCUSS'});
            tc.verifyEqual(fresh.validation.status,"comparison");
            tc.verifyEqual(fresh.validation.matchingRows,1);
            tc.verifyEqual(fresh.validation.matchingTrials,1);
            tc.verifyEqual(fresh.metrics.algorithm,["MNE";"FOCUSS"]);
        end
        function generatorChangeRejectedBeforeReplay(tc)
            c=tc.cfg;
            copyfile(fullfile(c.paths.sealRoot,'DataGeneration'),fullfile(c.outputDir,'DataGeneration'));
            c.paths.sealRoot = c.outputDir;
            plan = seal_mc_create_plan(c);
            file = fullfile(c.outputDir,'DataGeneration','seal_generate_waveform.m');
            fid=fopen(file,'a');
            fprintf(fid,'\n%% Changed code\n');
            fclose(fid);
            tc.verifyError(@()seal_mc_replay_trial(plan,1),'seal_mc:GeneratorChanged');
        end
        function legacyReplayStillAvailable(tc)
            c = tc.cfg;
            c.storageMode = 'snapshot';
            c.algorithms = {};
            run = run_seal_monte_carlo(c);
            % The legacy layout contained only metadata and a frozen head model.
            copyfile(fullfile(run.runDir,'metadata.mat'),c.outputDir);
            copyfile(fullfile(run.runDir,'model.mat'),c.outputDir);
            trial = seal_mc_replay_trial(c.outputDir,1);
            tc.verifyEqual(trial.seed,run.metadata.trial_seed(1));
            tc.verifyEqual(trial.metadata,trial.savedMetadata);
        end
        function bundledPlanUsesThisCheckout(tc)
            c = seal_mc_default_config('bem8');
            root = fileparts(fileparts(mfilename('fullpath')));
            plan = fullfile(root,'plans','bem8.mat');
            t = seal_mc_replay_trial(plan,7);
            tc.verifyEqual(t.cfg.paths.sealRoot,c.paths.sealRoot);
            tc.verifyEqual(t.cfg.paths.gainFile,c.paths.gainFile);
            tc.verifyEqual(t.metadata.case_id,'bem_07');
        end
        function generatedPlanAvoidsMachinePaths(tc)
            file = seal_mc_create_plan(tc.cfg);
            s = load(file);
            tc.verifyFalse(any(contains(struct2cell(s.recipe.paths),':')));
            tc.verifyEqual(s.recipe.pathBase,'SEAL');
        end
    end
end
