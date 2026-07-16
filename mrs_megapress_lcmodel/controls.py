from __future__ import annotations

from pathlib import Path


CONTROL_PROFILES = [
    "minimal",
    "phantom",
    "archive",
    "archived-control",
    "megapress",
    "manual-wide",
    "megapress-archive-refined",
    "megapress-fit-phase",
    "megapress-biggaba",
    "megapress-biggaba-mm",
    "megapress-biggaba-mm3co",
    "megapress-biggaba-mm3co-gsoft",
    "megapress-biggaba-mm3co-msoft",
    "press-biggaba",
    "fitchallenge-press",
]

# Backward-compatible aliases: old profile name -> current descriptive name.
CONTROL_PROFILE_ALIASES = {
    "megapress-scanner-dat": "megapress-fit-phase",
    "paper-archive": "archived-control",
}


def control_options(
    profile: str, variant: str, hzpppm: float | None = None
) -> list[tuple[str, str | float | int]]:
    profile = CONTROL_PROFILE_ALIASES.get(profile, profile)
    if profile == "archive":
        profile = "archived-control"
    if profile == "megapress":
        profile = "manual-wide"
    if profile == "megapress-biggaba":
        # In-vivo Big GABA MEGA-PRESS. Uses the FULL vendor basis (no chuse1
        # restriction) so the co-edited components - GSH, NAAG (and NAA residual)
        # for DIFF - are modelled, and enforces a STIFF spline baseline
        # (dkntmn=0.55 vs LCModel's default 0.15). With no explicit MM3co template
        # in the basis, the stiff baseline absorbs the ~3.0 ppm macromolecule
        # uniformly instead of a flexible baseline soaking up GABA+/Glx (Big GABA
        # consensus for edited spectra). No vitro=T (in-vivo); first-order phase is
        # left free (scanner .dat arrives un-phased).
        if variant == "diff":
            return [
                ("sptype", "'mega-press-3'"),
                ("ppmst", 4.2),
                ("ppmend", 0.2),
                ("dkntmn", 0.55),
            ]
        if variant == "off":
            return [
                ("ppmst", 4.0),
                ("ppmend", 0.2),
                ("dkntmn", 0.55),
            ]
        raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")
    if profile == "megapress-biggaba-mm":
        # Variant of megapress-biggaba tuned for a basis that already carries its
        # own MM/lipid functions (the Osprey-MM bases). Two changes vs the stiff
        # baseline profile: (1) NSIMUL=0 suppresses LCModel's built-in simulated
        # MM/lipid resonances so they do not double-count against the basis MM
        # (LCModel otherwise appends its standard MM09..Lip20 set); (2) a looser
        # spline (dkntmn=0.25) since the MM is now modelled explicitly rather than
        # absorbed into a stiff baseline.
        if variant == "diff":
            return [
                ("sptype", "'mega-press-3'"),
                ("ppmst", 4.2),
                ("ppmend", 0.2),
                ("dkntmn", 0.25),
                ("nsimul", 0),
            ]
        if variant == "off":
            return [
                ("ppmst", 4.0),
                ("ppmend", 0.2),
                ("dkntmn", 0.25),
                ("nsimul", 0),
            ]
        raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")
    if profile in (
        "megapress-biggaba-mm3co",
        "megapress-biggaba-mm3co-gsoft",
        "megapress-biggaba-mm3co-msoft",
    ):
        # Big GABA MEGA-PRESS with an EXPLICIT co-edited macromolecule at 3.0 ppm
        # (MM3co), so LCModel separates GABA from the overlapping MM instead of a
        # stiff spline absorbing it (docs/mm3co-scope.md). Faithful port of Osprey's
        # LCModel path (osp_fitInitialise.m): LCModel synthesises the MM via CHSIMU
        # rather than a basis-FID injection. NSIMUL=2 defines MM09 @ 0.915 ppm (AMP 3)
        # and the co-edited MM30 @ 3.0 ppm (AMP 2, FWHM = FWHMcoMM3=14 Hz -> ppm per
        # vendor via HZPPPM); CHCOMB reports GABA+ = GABA+MM30. The baseline is loosened
        # from the stiff dkntmn=0.55 (MM is now modelled, not absorbed).
        #
        # The plain profile (coMM3='fixedGauss') leaves GABA and MM30 unconstrained -
        # they are collinear at 3.0 ppm, so LCModel can drive GABA->0 (only the sum
        # GABA+MM30 is stable). The soft variants add an Osprey CHRATO prior to
        # stabilise the split: -gsoft ties GABA/MM30=1.0 (coMM3='1to1GABAsoft'),
        # -msoft ties MM30/MM09=0.66 (coMM3='3to2MMsoft').
        if variant == "diff":
            if hzpppm is None or hzpppm <= 0:
                raise ValueError(f"{profile}/diff needs hzpppm for the MM3co FWHM")
            fwhm_ppm = 14.0 / hzpppm  # FWHMcoMM3 (Hz) -> ppm
            opts: list[tuple[str, str | float | int]] = [
                ("sptype", "'mega-press-3'"),
                ("ppmst", 4.2),
                ("ppmend", 0.2),
                ("dkntmn", 0.25),
                ("nsimul", 2),
                ("chsimu(1)", "'MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.'"),
                ("chsimu(2)", f"'MM30 @ 3.0 +- .02 FWHM= .085 < {fwhm_ppm:.2f} +- .35 AMP= 2.'"),
                ("chcomb(1)", "'NAA+NAAG'"),
                ("chcomb(2)", "'Glu+Gln'"),
                ("chcomb(3)", "'GABA+MM30'"),
            ]
            if profile == "megapress-biggaba-mm3co-gsoft":
                opts.append(("chrato(1)", "'GABA/MM30 = 1.0 +- .1'"))
            elif profile == "megapress-biggaba-mm3co-msoft":
                opts.append(("chrato(1)", "'MM30/MM09 = 0.66 +- .2'"))
            return opts
        if variant == "off":
            # OFF (unedited) fit is unchanged from megapress-biggaba: MM3co only
            # affects the edited difference spectrum.
            return [
                ("ppmst", 4.0),
                ("ppmend", 0.2),
                ("dkntmn", 0.55),
            ]
        raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")
    if profile == "fitchallenge-press":
        # ISMRM 2016 fitting-challenge synthetic short-TE PRESS (TE=30 ms, 123.2 MHz),
        # quantified with the challenge's own provided basis (external/data-fitchallenge/
        # basis/press3T_30ms.BASIS). Standard PRESS analysis with LCModel's default
        # flexible baseline; simulated brain spectra (no vitro=T). The absolute scale
        # differs from the ground-truth institutional units, but the deliverable metric
        # (max-normalised MAE) and metab/Cr ratios are scale-invariant.
        if variant == "press":
            return [
                ("ppmst", 4.0),
                ("ppmend", 0.2),
            ]
        raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")
    if profile == "press-biggaba":
        # In-vivo Big GABA short-TE PRESS (TE=35 ms, unedited), quantified with the
        # official LCModel provided 3T PRESS TE35 basis. Standard PRESS analysis: full
        # metabolite fit range and LCModel's DEFAULT flexible spline baseline - unlike
        # the stiff MEGA baseline, short-TE PRESS has resolvable metabolites and a
        # standard basis, so no MM-absorbing stiffening is needed. In-vivo (no vitro=T);
        # the basis header declares SEQ='PRESS', so no sptype override.
        if variant == "press":
            return [
                ("ppmst", 4.0),
                ("ppmend", 0.2),
            ]
        raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")
    if profile == "minimal":
        return []
    if profile == "phantom":
        return [("vitro", "T")]
    if profile == "archived-control":
        return [
            ("ppmst", 4.2),
            ("ppmend", 0.2),
            ("vitro", "T"),
            ("sddegp", 0.0),
            ("degppm", 0.0),
        ]
    if profile in {"manual-wide", "megapress-archive-refined", "megapress-fit-phase"}:
        # megapress-fit-phase matches manual-wide (it deliberately omits the
        # sddegp=0/degppm=0 lines) so LCModel is free to fit a first-order phase.
        # Scanner .dat spectra arrive with an uncorrected first-order phase, unlike
        # the pre-phased archive/DICOM inputs that megapress-archive-refined targets.
        common: list[tuple[str, str | float | int]] = [("vitro", "T"), ("ppmend", 0.2)]
        if variant == "diff":
            options = common + [
                ("sptype", "'mega-press-3'"),
                ("ppmst", 4.2),
                ("nuse1", 4),
                ("chuse1(1)", "'NAA'"),
                ("chuse1(2)", "'GABA'"),
                ("chuse1(3)", "'Glu'"),
                ("chuse1(4)", "'Gln'"),
            ]
            if profile == "megapress-archive-refined":
                options.extend([("sddegp", 0.0), ("degppm", 0.0)])
            return options
        if variant == "off":
            options = common + [
                ("ppmst", 4.0),
                ("nuse1", 4),
                ("chuse1(1)", "'NAA'"),
                ("chuse1(2)", "'Cr'"),
                ("chuse1(3)", "'Glu'"),
                ("chuse1(4)", "'Gln'"),
            ]
            if profile == "megapress-archive-refined":
                options.extend([("sddegp", 0.0), ("degppm", 0.0)])
            return options
    raise ValueError(f"Unknown control profile/variant: {profile}/{variant}")


def apply_control_overrides(
    options: list[tuple[str, str | float | int]],
    overrides: list[tuple[str, str | float | int]] | None = None,
) -> list[tuple[str, str | float | int]]:
    if not overrides:
        return options
    override_names = {name.lower() for name, _ in overrides}
    merged = [(name, value) for name, value in options if name.lower() not in override_names]
    merged.extend(overrides)
    return merged


def write_raw(path: Path, fid, id_text: str) -> None:
    with path.open("w") as handle:
        print(" $NMID", file=handle)
        print(f" ID='{id_text}', FMTDAT='(2E15.6)'", file=handle)
        print(" VOLUME=1", file=handle)
        print(" TRAMP=1", file=handle)
        print(" $END", file=handle)
        for value in fid:
            print(f"{value.real:15.6E}{value.imag:15.6E}", file=handle)


def write_water_raw(path: Path, water_fid, id_text: str) -> None:
    """Write a water-unsuppressed reference FID for LCModel water scaling (FILH2O)."""
    write_raw(path, water_fid, id_text)


# Default pure-water proton concentration (mM) used as the water-scaling reference.
DEFAULT_WATER_CONCENTRATION = 55556.0 * 2  # 2 protons per H2O molecule


def write_control(
    path: Path,
    basis: Path,
    nunfil: int,
    deltat: float,
    hzpppm: float,
    key: str,
    profile: str,
    variant: str,
    *,
    water_reference: bool = False,
    water_filename: str = "data.h2o",
    water_concentration: float = DEFAULT_WATER_CONCENTRATION,
    water_attenuation: float = 1.0,
    metabolite_attenuation: float = 1.0,
    control_overrides: list[tuple[str, str | float | int]] | None = None,
) -> None:
    with path.open("w") as handle:
        print("$LCMODL", file=handle)
        if key:
            print(f"key={key}", file=handle)
        print(f"nunfil={nunfil}", file=handle)
        print(f"deltat={deltat:.12g}", file=handle)
        print(f"hzpppm={hzpppm:.12g}", file=handle)
        print(f"filbas='{basis}'", file=handle)
        print("filraw='data.raw'", file=handle)
        if water_reference:
            # Absolute (water-referenced) quantification: LCModel scales metabolite
            # amplitudes against the water-unsuppressed reference. Attenuation factors
            # default to 1.0 (no T1/T2 correction) - override per acquisition/tissue.
            print("dows=T", file=handle)
            print(f"filh2o='{water_filename}'", file=handle)
            print(f"wconc={water_concentration:.6g}", file=handle)
            print(f"atth2o={water_attenuation:.6g}", file=handle)
            print(f"attmet={metabolite_attenuation:.6g}", file=handle)
        print("filps='out.ps'", file=handle)
        print("filtab='out.table'", file=handle)
        print("filcoo='out.coord'", file=handle)
        print("ltable=7", file=handle)
        print("lcoord=9", file=handle)
        options = apply_control_overrides(control_options(profile, variant, hzpppm=hzpppm), control_overrides)
        for name, value in options:
            print(f"{name}={value}", file=handle)
        print("$END", file=handle)
