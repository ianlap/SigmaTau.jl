# umbrella_smoke.jl — the exported surface under a bare `using SigmaTau`, and
# FrequencyData dispatch on every estimator.

using Test
using Random
using SigmaTau

@testset "exported surface" begin
    public = Set([
        :AbstractTimingData, :PhaseData, :FrequencyData, :StabilityResult,
        :StabilitySuite, :SpectralResult, :DynamicStabilityResult,
        :ci_lower, :ci_upper, :DEFAULT_CONFIDENCE, :DEFAULT_DEVIATIONS,
        :TauMode, :AllTaus, :Octave, :HalfOctave, :QuarterOctave, :Decade,
        :HalfDecade, :tau_values, :tau_mode,
        :adev, :mdev, :tdev, :hdev, :mhdev, :htdev, :totdev, :mtotdev,
        :ttotdev, :htotdev, :mhtotdev, :mtie, :tierms, :pdev, :theo1, :theoh,
        :dadev, :dhdev, :stability, :deviation, :estimators, :summarize,
        :sample_statistics, :sample_histogram, :acf,
        :ncornered_hat, :groslambert, :HatResult, :StreamingStability, :snapshot, :nsamples,
        :identify_noise, :noise_id_nnls, :calculate_edf, :confidence_intervals, :bias_correction,
        :bias_b1, :bias_b2, :bias_b3,
        :LiveStability, :SimulatedSource, :InstrumentSource, :read_reading,
        :psd_y, :psd_x, :ssb_phase_noise, :integrated_jitter, :spectrum_sigma, :noise_gen,
        :cross_psd_y, :cross_psd_x, :cross_adev, :CrossSpectralResult, :CrossStabilityResult,
        :read_phase, :read_frequency, :read_data, :detect_format, :INPUT_FORMATS,
        :start_time, :TELECOM_MASKS, :telecom_mask, :mask_check,
        :save, :load,
        :detrend, :fillgaps, :find_outliers, :remove_outliers,
        :drift_fit, :DriftFit,
        :powerlaw_fit, :PowerLawFit, :powerlaw_sigma, :powerlaw_psd,
        :ClockModel, :clock_model, :state_transition, :process_noise,
        :NoiseFit, :noise_fit, :add_component!, :undo!, :noise_residual,
        :KalmanResult, :kalman_filter, :kalman_smooth, :holdover_error, :innovation_check, :simulate_clock,
        :prediction_error, :tune_q, :holdover, :HoldoverResult, :HoldoverPrediction,
        :SteeringGains, :steering_gains, :lqg_gains, :steering_poles, :steer, :SteeringResult, :SteeringPrediction,
        :ClockComparisons, :simulate_ensemble, :clock_models,
        :TimescaleResult, :timescale, :timescale_phase, :implicit_mean])
    @test setdiff(Set(names(SigmaTau)), [:SigmaTau]) == public
    # The kernels stay internal but reachable as SigmaTau._adev_core etc.
    @test isdefined(SigmaTau, :_adev_core)
end

@testset "FrequencyData dispatch on every estimator" begin
    y = randn(MersenneTwister(20260509), 200) .* 1e-9
    fd = FrequencyData(y, 1.0)
    pd = PhaseData([0.0; cumsum(y)], 1.0)
    fns = (adev, mdev, tdev, hdev, mhdev, htdev, totdev, mtotdev, ttotdev,
           htotdev, mhtotdev, mtie, tierms, pdev)
    @test isempty([f for f in fns if !(f(fd, [1, 2, 4]; ci=false).dev ≈
                                       f(pd, [1, 2, 4]; ci=false).dev)])
end
