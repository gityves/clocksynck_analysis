"""A602: the arms compared, fixed from the metadata (GEO records, two papers' methods) before any is scored (2026-12-24).

pool: arms under the disturbance. Not pooled: recovery after it, timed feeding on top of it (H602.4), food by day on a normal light cycle.
Hours: those of the light cycle the animals live in as labelled by the authors; GSE355191 and GSE167443 do not say whether labels follow the new cycle."""


def _a(study, bundle, organ, disturbance, case, control, pool=True, role="disturbed"):
    return dict(study=study, bundle=bundle, organ=organ, disturbance=disturbance, case=case, control=control, pool=pool, role=role)


L, V = "c602_GSE65346_liver", "Van Dycke 2015"
ARMS = [
    _a("GSE167443", "c602_GSE167443_liver", "Liver", "cycle advanced 8 h every week, 15 weeks, fat diet; females", "misaligned_f", "control_f"),
    _a("GSE167443", "c602_GSE167443_liver", "Liver", "the same, males", "misaligned_m", "control_m"),
    _a(V, L, "Liver", "cycle delayed 8 h, once", "cw_one_shift", "control"),
    _a(V, L, "Liver", "cycle advanced 8 h, once", "ccw_one_shift", "control"),
    _a(V, L, "Liver", "cycle delayed 8 h every 5 days, six times", "cw_two_shifts", "control"),          # GEO title "two shifts", paper: six
    _a(V, L, "Liver", "cycle advanced 8 h every 5 days, six times", "ccw_two_shifts", "control"),
    _a(V, L, "Liver", "5 days after six delays", "cw_recovery5", "control", False, "recovery"),
    _a(V, L, "Liver", "5 days after six advances", "ccw_recovery5", "control", False, "recovery"),
    _a(V, L, "Liver", "14 days after six delays", "cw_recovery14", "control", False, "recovery"),
    _a(V, L, "Liver", "14 days after six advances", "ccw_recovery14", "control", False, "recovery"),
    _a("GSE355191", "c602_GSE355191_liver", "Liver", "cycle advanced by 6 h", "advance6", "control"),
    _a("GSE355191", "c602_GSE355191_liver", "Liver", "cycle advanced by 12 h", "advance12", "control"),
    _a("GSE124870", "c602_GSE124870_heart", "Heart", "work 9:00-17:00, rats, 5 weeks", "shift_foodany", "control"),
    _a("GSE124870", "c602_GSE124870_heart", "Heart", "the same work, food at night only", "shift_foodnight", "control", False, "timed feeding"),
    _a("GSE165198", "c602_GSE165198_pancreas", "Pancreas", "cycle advanced 8 h every 2-3 days, 4 weeks; males", "phaseshift_m", "normal_m"),
    _a("GSE165198", "c602_GSE165198_pancreas", "Pancreas", "the same, females", "phaseshift_f", "normal_f"),
    _a("GSE182931", "c602_GSE182931_islets", "Islets", "constant light, 8 weeks", "constant_light", "control"),
    _a("GSE182931", "c602_GSE182931_islets", "Islets", "constant light, food within 8 h", "constant_light_trf", "control", False, "timed feeding"),
    _a("GSE280123", "c602_GSE280123_colon_salt", "Colon", "food by day, low salt (against food by night)", "low_salt_day", "low_salt_night", False, "food by day"),
    _a("GSE280123", "c602_GSE280123_colon_salt", "Colon", "food by day, high salt (against food by night)", "high_salt_day", "high_salt_night", False, "food by day"),
]
SCALE = {L: "ln_ratio"}                                                                # two-colour arrays: natural log against a common reference

# Three more series for A598 (which clock is missing where), read with its own code: descriptive, found after A598 was scored
MORE_598 = [
    dict(study="GSE280123", bundle="c602_GSE280123_colon_bmal1ko", organ=None, kind="clock missing here only", case="gut_bmal1_ko", control="control_wt"),
    dict(study="GSE308276", bundle="c602_GSE308276_gastroc", organ="Muscle", kind="clock missing in the liver only", case="liver_bmal1_ko", control="control_wt"),
    dict(study="GSE212079", bundle="c602_GSE212079_muscle", organ="Muscle", kind="liver made of human cells", case="humanized_liver", control="murinized_control"),
]
