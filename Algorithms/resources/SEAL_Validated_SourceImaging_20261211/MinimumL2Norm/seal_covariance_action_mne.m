function [source, param] = seal_covariance_action_mne(data, leadfield, noiseCovariance, regularization, covarianceAction)
%SEAL_COVARIANCE_ACTION_MNE Solve MNE without materializing source covariance.

[dataW, leadfieldW, whitener] = invertmeeg_private_whiten( ...
    data, leadfield, noiseCovariance, false);
covarianceLeadfield = covarianceAction(leadfieldW');
[inverseW, lambdaSquared] = seal_mne_sensor_solve( ...
    dataW, leadfieldW, covarianceLeadfield, regularization);
source = inverseW * dataW;

param = struct('InverseOperator', inverseW * whitener, ...
    'WhitenedInverseOperator', inverseW, 'WhiteningMatrix', whitener, ...
    'RegularizationParameter', sqrt(lambdaSquared));
end
