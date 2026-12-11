function [Source_TFMxNE, Param_TFMxNE] = seal_TFMxNE(Data,L,varargin)
%SEAL_TFMXNE Time-frequency mixed norm with MNE-style active-set BCD.
% Existing TimeStep=4, WindowSize=80, SpatialReg=90, TemporalReg=30,
% MaxIterations=50, Tolerance=1e-3, Lipschitz=[], NumOrientations=1 remain.
%
% SpatialReg/TemporalReg retain the legacy STOUT threshold convention. For
% fixed orientations gain=L*diag(weights)/basepar, where
% basepar=.01*max(abs((L*diag(weights))'*Data)). Grouped orientations use
% the maximum group Frobenius norm (corrected orientation grouping).
% Their sum is NOT MNE percentage alpha; EffectiveMneAlpha records it.
%
% Optional Alpha (0..100) and L1Ratio (0..1) select MNE percentage mode.
% Supply both without explicit SpatialReg or TemporalReg. The mapping is
% alpha_space=Alpha*(1-L1Ratio), alpha_time=Alpha*L1Ratio after MNE scaling.
% Existing inverse-column-norm weighting is retained and returned; it is
% not identical to every MNE depth-prior setting. Data and L must already
% share an analysis space; no whitening, edge taper or debias is applied.
%
% MaxIterations bounds both restricted BCD sweeps per active-set solve and
% active-set expansion rounds. The outer cap prevents MNE1.6's unbounded
% outer loop; exhaustion is reported, not called convergence.
% Tolerance now bounds duality gap / ||Data||F^2. Lipschitz, if supplied,
% is a common upper bound on the block curvatures.
%
% Outputs retain ActiveSet (row component mask), Lipschitz (maximum block
% curvature) and FinalError (legacy spectral-norm coefficient change over the
% last active-set round; Inf when support changes). Stopping uses the new
% RelativeDualGap/Converged fields, not FinalError.
% Source amplitudes undo gain scaling; post-hoc sensor-norm fitting is removed.
p=inputParser;p.CaseSensitive=false;
addRequired(p,'Data',@(x)isnumeric(x)&&ismatrix(x));
addRequired(p,'L',@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'TimeStep',4,@isscalar);addParameter(p,'WindowSize',80,@isscalar);
addParameter(p,'SpatialReg',90,@isscalar);addParameter(p,'TemporalReg',30,@isscalar);
addParameter(p,'MaxIterations',50,@isscalar);addParameter(p,'Tolerance',1e-3,@isscalar);
addParameter(p,'Lipschitz',[],@(x)isempty(x)||isscalar(x));
addParameter(p,'NumOrientations',1,@isscalar);
addParameter(p,'Alpha',[],@(x)isempty(x)||isscalar(x));
addParameter(p,'L1Ratio',[],@(x)isempty(x)||isscalar(x));
parse(p,Data,L,varargin{:});opts=p.Results;
validateattributes(Data,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(L,{'numeric'},{'real','finite','2d','nonempty'});
Data=double(Data);L=double(L);
nd=double(opts.NumOrientations);[channels,~]=size(Data);sources=size(L,2);
if ~ismember(nd,[1,3])||size(L,1)~=channels||mod(sources,nd)
    error('seal_TFMxNE:Dimensions','Channel and orientation dimensions must agree.');
end
ws=opts.WindowSize;step=opts.TimeStep;
if ~isfinite(ws)||ws<4||mod(ws,4)||~isfinite(step)||step<2||mod(step,2)||mod(ws,step)||step>ws/2
    error('seal_TFMxNE:InvalidWindow','WindowSize must be a multiple of4; TimeStep must be an even divisor no greater than half the window.');
end
validateattributes(opts.MaxIterations,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(opts.Tolerance,{'numeric'},{'real','finite','scalar','nonnegative'});
percent=~isempty(opts.Alpha)||~isempty(opts.L1Ratio);
if percent
    if isempty(opts.Alpha)||isempty(opts.L1Ratio)
        error('seal_TFMxNE:IncompleteRegularization','Alpha and L1Ratio must be supplied together.');
    end
    if ~all(ismember({'SpatialReg','TemporalReg'},p.UsingDefaults))
        error('seal_TFMxNE:ConflictingRegularization','Do not mix Alpha/L1Ratio with explicit SpatialReg/TemporalReg.');
    end
    validateattributes(opts.Alpha,{'numeric'},{'real','finite','scalar','>=',0,'<=',100});
    validateattributes(opts.L1Ratio,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
    ratio=double(opts.L1Ratio);space=double(opts.Alpha)*(1-ratio);temporal=double(opts.Alpha)*ratio;
else
    validateattributes(opts.SpatialReg,{'numeric'},{'real','finite','scalar','nonnegative'});
    validateattributes(opts.TemporalReg,{'numeric'},{'real','finite','scalar','nonnegative'});
    space=double(opts.SpatialReg);temporal=double(opts.TemporalReg);
    ratio=temporal/max(space+temporal,realmin);
end
power=reshape(sum(L.^2,1),nd,[]);sensitivity=sqrt(sum(power,1));
locationWeights=zeros(size(sensitivity));visible=sensitivity>0;
locationWeights(visible)=1./sensitivity(visible);
if any(visible),locationWeights(visible)=max(locationWeights(visible),.01*max(locationWeights));end
weights=repelem(locationWeights,nd);weighted=L.*weights;
[sourceScaled,meta]=seal_tfmxne_bcd(Data,weighted,space,temporal,ratio,percent,opts);
Source_TFMxNE=sourceScaled.*weights';
Param_TFMxNE=meta;Param_TFMxNE.OptionsPassed=opts;
Param_TFMxNE.SourceWeighting=weights(:);
Param_TFMxNE.RegularizationMode='legacy STOUT thresholds';
if percent,Param_TFMxNE.RegularizationMode='MNE alpha/l1_ratio';end
end
