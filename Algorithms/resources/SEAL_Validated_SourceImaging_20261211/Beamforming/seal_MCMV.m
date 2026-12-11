function [Source_MCMV,Param_MCMV]=seal_MCMV(Data,L,varargin)
%SEAL_MCMV Finite-network multiple-constrained minimum-variance beamformer.
% Existing inputs and location-by-time outputs are retained. nd=3 returns
% scalar estimates in the reported optimal orientations.
% Thus each location contributes one oriented constraint, not three vector
% constraints; a three-component joint vector output is not implemented.
%
% SourceSelection='auto' (default) treats Nlocations<=Nsensors as a known
% network; larger grids use greedy joint MAI/MER localization. 'all' requires
% the entire supplied network to be identifiable. 'search' always searches.
% SourceIndices explicitly specifies a network within the full input grid.
% Unselected Source/InverseOperator rows are zero, never minimum-norm fill.
% MaxSources is a search budget, default min(20,max(1,Nsensors-1)).
% SelectionTolerance=.05 controls the residual/noise allowance; RankTolerance
% =1e-10 rejects dependent normalized constraints. For free orientations in
% a specified network, coordinate ascent refines the joint localizer, with
% OrientationMaxIterations=20 and OrientationTolerance=1e-6.
% If independent best directions are dependent, a deterministic augmenting
% exchange finds one independent gain column per location before refinement;
% failure of the independent directions alone does not reject the network.
%
% Search retains previous sources and maximizes each next joint power/noise
% trace localizer (Moiseev et al., 2011, doi:10.1016/j.neuroimage.2011.05.081).
% Its noise-discrepancy stopping is an explicit SEAL workflow extension,
% not reproduction of unavailable author search code. It uses no true source
% locations/count. Its sampling allowance assumes independent Gaussian noise;
% adaptive selection / temporal correlation prevent treating it as a p-value.
% StopReason distinguishes discrepancy, exhausted independent candidates,
% absent positive localizer increment, and computational MaxSources budget.
%
% DataCovariance defaults to centered sample covariance. RegularizationParameter
% retains trace-scaled identity loading (default1e-3). Supplied NoiseCovariance
% is honored, including identity; omission uses the legacy harmonic estimate.
% EvokedCovariance selects the evoked MER power localizer. Otherwise measured
% DataCovariance, rather than artificial diagonal loading, defines power.
% In evoked search, both localizer and stopping use EvokedCovariance.
% NoiseCovariance must be supplied on that averaged-response covariance
% scale; no number-of-averages conversion is inferred. The covariance's
% sample count is unknown, so the stop uses only SelectionTolerance, not
% the unrelated sample count in Data. Known-network modes need no stop.
% If known-network noise is omitted, BeamSNR uses only the legacy noise
% estimate; it is not an absolute calibrated evoked-response SNR.
%
% Existing fields InverseOperator, OptimalOrientations, SourceOrder, BeamSNR
% remain. SourceOrder has selected sources first, then unselected locations;
% BeamSNR is the selected-network per-source power/noise ratio (minus1 for
% induced data). New SelectedIndices, SelectionHistory, ConstraintError and
% StopReason expose feasibility and the selection decision. Explicit dependent
% networks error rather than silently pseudoinvert an impossible WH=I.
p=inputParser;p.CaseSensitive=false;
addRequired(p,'Data',@(x)isnumeric(x)&&ismatrix(x));
addRequired(p,'L',@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'DataCovariance',[],@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'NoiseCovariance',[],@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'EvokedCovariance',[],@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'RegularizationParameter',1e-3,@(x)isscalar(x)&&isfinite(x)&&x>=0);
addParameter(p,'NumOrientations',1,@(x)isscalar(x)&&ismember(x,[1 3]));
addParameter(p,'SourceSelection','auto',@(x)ischar(x)||isstring(x));
addParameter(p,'SourceIndices',[],@(x)isempty(x)||(isnumeric(x)&&isvector(x)));
addParameter(p,'MaxSources',[],@(x)isempty(x)||(isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x)));
addParameter(p,'SelectionTolerance',.05,@(x)isscalar(x)&&isfinite(x)&&x>=0);
addParameter(p,'RankTolerance',1e-10,@(x)isscalar(x)&&isfinite(x)&&x>0&&x<1);
addParameter(p,'OrientationMaxIterations',20,@(x)isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x));
addParameter(p,'OrientationTolerance',1e-6,@(x)isscalar(x)&&isfinite(x)&&x>0);
parse(p,Data,L,varargin{:});o=p.Results;
validateattributes(L,{'numeric'},{'real','finite','2d','nonempty'});
validateattributes(Data,{'numeric'},{'real','finite','2d'});
[M,NC]=size(L);nd=o.NumOrientations;
if mod(NC,nd)~=0||(~isempty(Data)&&size(Data,1)~=M)
    error('seal_MCMV:DimensionMismatch','Data, leadfield and orientations disagree.');
end
N=NC/nd;T=size(Data,2);mode=lower(char(o.SourceSelection));
if ~ismember(mode,{'auto','all','search'})
    error('seal_MCMV:SourceSelection','SourceSelection must be auto, all or search.');
end
Cy=o.DataCovariance;
if isempty(Cy)
    if isempty(Data)||T<2,error('seal_MCMV:MissingCovariance','Supply covariance or at least two samples.');end
    centered=Data-mean(Data,2);Cy=centered*centered'/(T-1);
end
Cy=covariance(Cy,M,'DataCovariance');scale=trace(Cy)/M;
if scale==0,scale=1;end
R=Cy+o.RegularizationParameter*scale*eye(M);
[factor,status]=chol(R,'lower');
if status~=0,error('seal_MCMV:SingularDataCovariance','Loaded covariance must be positive definite; increase regularization.');end
iR=factor'\(factor\eye(M));estimatedNoise=isempty(o.NoiseCovariance);
if estimatedNoise,Cn=M/trace(iR)*eye(M);else,Cn=covariance(o.NoiseCovariance,M,'NoiseCovariance');end
[~,noiseStatus]=chol(Cn);
if noiseStatus~=0,error('seal_MCMV:InvalidNoiseCovariance','Noise must be positive definite in the retained sensor space.');end
evoked=~isempty(o.EvokedCovariance);powerCov=Cy;
if evoked,powerCov=covariance(o.EvokedCovariance,M,'EvokedCovariance');end
noiseMetric=iR*Cn*iR;powerMetric=iR*powerCov*iR;
noiseL=noiseMetric*L;powerL=powerMetric*L;
orientations=zeros(nd,N);selected=[];H=zeros(M,0);weights=zeros(0,M);
history=struct('Index',{},'JointLocalizer',{},'Increment',{},'Rank',{}, ...
    'ConstraintError',{},'ResidualEnergy',{},'NoiseEnergy',{},'NoiseThreshold',{});
indices=o.SourceIndices(:)';
if ~isempty(indices)
    if ~isreal(indices)||any(~isfinite(indices)|indices~=fix(indices)|indices<1|indices>N)||numel(unique(indices))~=numel(indices)
        error('seal_MCMV:SourceIndices','SourceIndices must contain unique valid locations.');
    end
    mode='indices';
elseif strcmp(mode,'auto')
    if N<=M,mode='all';else,mode='search';end
end
if strcmp(mode,'all'),indices=1:N;end
maxSources=o.MaxSources;
if isempty(maxSources),maxSources=min(20,max(1,M-1));end
maxSources=min([maxSources,M,N]);
selectionSamples=T;
if evoked
    selectionSamples=0;
    if strcmp(mode,'search')&&estimatedNoise
        error('seal_MCMV:EvokedNoiseRequired', ...
            'Evoked search requires NoiseCovariance matched to the averaged-response covariance scale.');
    end
end
orientationIterations=0;orientationConverged=true;
[residualEnergy,~,threshold]=discrepancy(powerCov,Cn,H,weights,selectionSamples,o.SelectionTolerance);
if ~strcmp(mode,'search')
    if numel(indices)>M,error('seal_MCMV:DependentConstraints','More constraints than sensors.');end
    for loc=indices
        cols=(loc-1)*nd+(1:nd);h=L(:,cols);G=h'*noiseL(:,cols);
        [u,~]=bestOrientation(h'*powerL(:,cols),G,o.RankTolerance,norm(G,2));
        if isempty(u),error('seal_MCMV:DependentConstraints','Requested location has no observable orientation.');end
        orientations(:,loc)=u;H(:,end+1)=h*u; %#ok<AGROW>
    end
    if nd>1
        initialSpectrum=svd(H./sqrt(sum(H.^2,1)),'econ');
        if min(initialSpectrum)<=o.RankTolerance*max(initialSpectrum)
            cols=reshape((indices-1)*nd+(1:nd)',1,[]);
            [H,orientations(:,indices)]=feasibleNetwork(L(:,cols),nd,o.RankTolerance);
        end
    end
    weights=jointWeights(H,iR,o.RankTolerance);selected=indices;
    if nd>1
        orientationConverged=false;
        for iteration=1:o.OrientationMaxIterations
            previous=H./sqrt(sum(H.^2,1));
            for index=1:numel(indices)
                loc=indices(index);cols=(loc-1)*nd+(1:nd);
                other=setdiff(1:numel(indices),index);
                [~,direction]=candidateScores(L(:,cols),noiseL(:,cols),powerL(:,cols), ...
                    H(:,other),noiseMetric,powerMetric,nd,o.RankTolerance);
                if any(direction),orientations(:,loc)=direction;H(:,index)=L(:,cols)*direction;end
            end
            orientationIterations=iteration;
            current=H./sqrt(sum(H.^2,1));
            if max(1-abs(sum(current.*previous,1)))<o.OrientationTolerance
                orientationConverged=true;break;
            end
        end
        weights=jointWeights(H,iR,o.RankTolerance);
    end
    stop='specified_network';
else
    stop='max_sources';baseScore=0;
    for step=1:maxSources
        if residualEnergy<=threshold,stop='noise_discrepancy';break;end
        [scores,directions]=candidateScores(L,noiseL,powerL,H,noiseMetric,powerMetric,nd,o.RankTolerance);
        scores(selected)=-Inf;[increment,loc]=max(scores);
        if ~isfinite(increment),stop='no_independent_candidates';break;end
        % Short-window sample covariances can give single-source SNR<1 even
        % when global signal is strong. Such cancellation is not a no-source
        % test; the residual/noise discrepancy handles that decision instead.
        if increment<=0
            stop='no_positive_localizer_increment';break;
        end
        u=directions(:,loc);cols=(loc-1)*nd+(1:nd);candidateH=[H,L(:,cols)*u];
        candidateWeights=jointWeights(candidateH,iR,o.RankTolerance);
        H=candidateH;weights=candidateWeights;selected(end+1)=loc;orientations(:,loc)=u; %#ok<AGROW>
        baseScore=baseScore+increment;
        [residualEnergy,noiseEnergy,threshold]=discrepancy(powerCov,Cn,H,weights,selectionSamples,o.SelectionTolerance);
        history(end+1)=struct('Index',loc,'JointLocalizer',baseScore,'Increment',increment, ...
            'Rank',numel(selected),'ConstraintError',norm(weights*H-eye(numel(selected)),'fro'), ...
            'ResidualEnergy',residualEnergy,'NoiseEnergy',noiseEnergy,'NoiseThreshold',threshold); %#ok<AGROW>
        if residualEnergy<=threshold,stop='noise_discrepancy';break;end
    end
end
W=zeros(N,M);W(selected,:)=weights;
Source_MCMV=[];if ~isempty(Data),Source_MCMV=W*Data;end
snr=[];
if ~isempty(selected)
    snr=diag(weights*powerCov*weights')./diag(weights*Cn*weights');
    if ~evoked,snr=snr-1;end
end
Param_MCMV=struct('InverseOperator',W,'OptimalOrientations',orientations, ...
    'SourceOrder',[selected,setdiff(1:N,selected,'stable')],'BeamSNR',snr(:)', ...
    'SelectedIndices',selected,'SelectionMode',mode,'SelectionHistory',history, ...
    'SelectedLeadfield',H,'ConstraintRank',numel(selected), ...
    'SelectionPowerIsEvoked',evoked,'SelectionSampleCount',selectionSamples, ...
    'StopReason',stop,'NumIterationsPerformed',numel(history),'MaxSources',maxSources, ...
    'ConstraintError',norm(weights*H-eye(numel(selected)),'fro'), ...
    'OrientationIterations',orientationIterations,'OrientationConverged',orientationConverged, ...
    'NoiseCovariance',Cn,'NoiseCovarianceEstimated',estimatedNoise, ...
    'DataCovariance',Cy,'RegularizedDataCovariance',R,'OptionsPassed',o);
end

function C=covariance(C,M,name)
validateattributes(C,{'numeric'},{'real','finite','size',[M M]},mfilename,name);
C=(C+C')/2;values=eig(C);
if min(values)<-1e-10*max(max(abs(values)),realmin)
    error('seal_MCMV:InvalidCovariance','%s must be positive semidefinite.',name);
end
end

function W=jointWeights(H,iR,tolerance)
norms=sqrt(sum(H.^2,1));
if any(norms==0)||size(H,2)>size(H,1)
    error('seal_MCMV:DependentConstraints','Source constraints are not identifiable.');
end
scaled=H./norms;s=svd(scaled,'econ');
if isempty(s)||min(s)<=tolerance*max(s)
    error('seal_MCMV:DependentConstraints','Source constraints are linearly dependent.');
end
Q=scaled'*iR*scaled;Q=(Q+Q')/2;[factor,status]=chol(Q,'lower');
if status~=0,error('seal_MCMV:DependentConstraints','Joint constraint Gram matrix is singular.');end
W=(factor'\(factor\(scaled'*iR)))./norms';
if norm(W*H-eye(size(H,2)),'fro')>1e-7*sqrt(size(H,2))
    error('seal_MCMV:ConstraintAccuracy','Joint unit-gain constraints could not be satisfied numerically.');
end
end

function [H,directions]=feasibleNetwork(L,nd,tolerance)
% Independent representatives of grouped columns form a linear/partition
% matroid intersection. A shortest augmenting exchange path can reassign
% earlier groups; sequential greedy orientation alone cannot do this.
N=size(L,2)/nd;lengths=sqrt(sum(L.^2,1));V=L./max(lengths,realmin);
chosen=zeros(1,N);
for newGroup=1:N
    S=V(:,chosen(1:newGroup-1));[Q,~]=qr(S,0);
    queue=(newGroup-1)*nd+(1:nd);head=1;found=0;
    visited=false(1,N);visited(newGroup)=true;parent=zeros(1,N);
    while head<=numel(queue)
        column=queue(head);head=head+1;
        if lengths(column)==0,continue;end
        v=V(:,column);residual=v-Q*(Q'*v);
        if norm(residual)>tolerance,found=column;break;end
        coefficients=S\v;
        exchange=find(abs(coefficients)>tolerance*max(abs(coefficients)));
        for group=exchange(:)'
            if ~visited(group)
                visited(group)=true;parent(group)=column;
                queue=[queue,(group-1)*nd+(1:nd)]; %#ok<AGROW>
            end
        end
    end
    if found==0
        error('seal_MCMV:DependentConstraints','No numerically independent direction exists for every requested location.');
    end
    while found~=0
        group=ceil(found/nd);chosen(group)=found;found=parent(group);
    end
end
directions=zeros(nd,N);axis=mod(chosen-1,nd)+1;
directions(sub2ind([nd N],axis,1:N))=1;H=L(:,chosen);
end

function [scores,directions]=candidateScores(L,noiseL,powerL,H,noiseMetric,powerMetric,nd,tolerance)
N=size(L,2)/nd;directions=zeros(nd,N);scores=-Inf(1,N);
crossT=zeros(0,size(L,2));crossS=crossT;solved=crossT;Sr=zeros(0);
if ~isempty(H)
    Z=H./sqrt(sum(H.^2,1));Tr=Z'*noiseMetric*Z;Sr=Z'*powerMetric*Z;
    crossT=Z'*noiseL;crossS=Z'*powerL;solved=Tr\crossT;
end
if nd==1
    T=sum(L.*noiseL,1);S=sum(L.*powerL,1);
    D=S-2*sum(crossS.*solved,1)+sum(solved.*(Sr*solved),1);
    F=T-sum(crossT.*solved,1);keep=F>max(tolerance*T,realmin);
    scores(keep)=D(keep)./F(keep);directions(keep)=1;return;
end
for loc=1:N
    cols=(loc-1)*nd+(1:nd);h=L(:,cols);T=h'*noiseL(:,cols);S=h'*powerL(:,cols);
    D=S-crossS(:,cols)'*solved(:,cols)-solved(:,cols)'*crossS(:,cols)+solved(:,cols)'*Sr*solved(:,cols);
    F=T-crossT(:,cols)'*solved(:,cols);
    [u,value]=bestOrientation(D,F,tolerance,norm(T,2));
    if ~isempty(u),directions(:,loc)=u;scores(loc)=value;end
end
end

function [u,value]=bestOrientation(S,T,tolerance,referenceScale)
u=[];value=-Inf;S=(S+S')/2;T=(T+T')/2;
[V,D]=eig(T);d=real(diag(D));keep=d>max(referenceScale*tolerance,realmin);
if ~any(keep),return;end
Q=V(:,keep)./sqrt(d(keep))';A=Q'*S*Q;[U,E]=eig((A+A')/2);
[value,index]=max(real(diag(E)));u=real(Q*U(:,index));u=u/norm(u);
[~,pivot]=max(abs(u));if u(pivot)<0,u=-u;end
end

function [energy,noise,threshold]=discrepancy(Cy,Cn,H,W,T,tolerance)
P=eye(size(Cy))-H*W;N=P*Cn*P';energy=real(trace(P*Cy*P'));noise=real(trace(N));
allowance=tolerance*noise;
% Var(trace(sample covariance))=2*trace(N^2)/(T-1) for Gaussian noise.
% sqrt(19*variance) is the one-sided95% Cantelli allowance before adaptation.
if T>1,allowance=max(allowance,sqrt(38*sum(N(:).^2)/(T-1)));end
threshold=noise+allowance;
end
