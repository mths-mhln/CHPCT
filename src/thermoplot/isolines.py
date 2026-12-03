###########################################
# Imports
###########################################
import copy

from thermoplot.utils import extract_critical_point
from thermoplot.config import Config
from thermoplot.coolprop_interface import CoolPropAbstractState

import numpy as np





###########################################
# Isoline generation - General
###########################################
def construct_saturation_dome(config: type[Config], AS: type[CoolPropAbstractState]) -> np.ndarray:
    """
    Constructs the saturation dome by evaluating the saturation branches at control points of the independent variable, and combining these with the critical point coordinates. 
    The saturation dome is returned as an array of coordinates.

    Attributes
    ----------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.

    Returns
    -------
    
    """
    # independent variable is the vertical axis variable in the diagram. This is necessary to obtain determinate thdy pairs. 
    iv_type = config.thermoplot_settings["diagram_type"][0]
    dv_type = config.thermoplot_settings["diagram_type"][-1]

    # extract independent variable range and get control points of iv at which to evaluate isoline.
    # dome extends only to critical point, so place that as upper bound.
    iv_range = copy.deepcopy(config.thermoplot_settings[f"{iv_type}_range"])
    iv_crit = AS.PropsSI(f"{iv_type}crit")
    iv_range[1] = min(iv_range[1], iv_crit)

    # Split range into segment until 5% below critical point. *2 for additional resolution
    if config.thermoplot_settings["diagram_type"] == "TS":
        iv_cp = np.linspace(iv_range[0], iv_range[1], config.thermoplot_settings["n_pts"]*2)
    elif config.thermoplot_settings["diagram_type"] == "PH":
        iv_cp = np.geomspace(iv_range[0], iv_range[1], config.thermoplot_settings["n_pts"]*2)

    # evaluate saturation dome branches left and right of critical point at control points. 
    dome_coords_Q_0 = np.column_stack((AS.PropsSI(dv_type, iv_type, iv_cp, "Q", 0), iv_cp)) # Q = 0 isoline
    dome_coords_Q_1 = np.column_stack((AS.PropsSI(dv_type, iv_type, iv_cp, "Q", 1), iv_cp)) # Q = 1 isoline

    # evaluate critical point coordinates and combine with dome branches
    crit_coords = extract_critical_point(config, AS)
    dome_coords = np.concatenate([dome_coords_Q_0[:-1], crit_coords, dome_coords_Q_1[:-1][::-1]]) # combine into single array of coordinates for saturation dome

    return dome_coords



def construct_spinodals(config: type[Config], AS: type[CoolPropAbstractState]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Constructs the liquid and vapour spinodals, the limits of metastability at which (dp/drho)_T = 0, and the metastable zones between the saturation dome
    and the spinodals: superheated liquid (between the Q = 0 line and the liquid spinodal) and supersaturated vapour (between the Q = 1 line and the vapour spinodal).

    Along an isotherm inside the saturation dome, the equation of state gives (dp/drho)_T > 0 from the saturated vapour density up to the vapour spinodal,
    (dp/drho)_T < 0 in the unstable region in between, and (dp/drho)_T > 0 again from the liquid spinodal up to the saturated liquid density. Hence, for each
    control temperature, (dp/drho)_T is evaluated on a grid of densities between the saturated vapour and liquid density, and the spinodals are the first sign
    change seen from the vapour side and the first sign change seen from the liquid side. Multiparameter equations of state oscillate inside the unstable region,
    which produces additional sign changes in between. These are ignored by searching from both sides.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.

    Returns
    -------
    spinodal_liquid_coords: np.ndarray
        Array of coordinates of the liquid spinodal, from the lowest temperature up to the critical point.
    spinodal_vapour_coords: np.ndarray
        Array of coordinates of the vapour spinodal, from the lowest temperature up to the critical point.
    superheated_liquid_zone: np.ndarray
        Closed polygon of the superheated liquid zone: up the Q = 0 line to the critical point, and back down along the liquid spinodal.
    supersaturated_vapour_zone: np.ndarray
        Closed polygon of the supersaturated vapour zone: up the Q = 1 line to the critical point, and back down along the vapour spinodal.
    """
    # independent variable is the vertical axis variable in the diagram, dependent variable the horizontal axis variable.
    iv_type = config.thermoplot_settings["diagram_type"][0]
    dv_type = config.thermoplot_settings["diagram_type"][-1]

    # The spinodal condition is defined along isotherms, hence temperature is the control variable for both diagram types. On a TS diagram, the lowest
    # temperature is the bottom of the plot, but not below the triple point. On a PH diagram, it is the triple point temperature: the vapour spinodal lies
    # above the saturation pressure, so at the saturation temperature of the lowest pressure of the plot it would still end inside the plot. Starting at
    # the triple point lets the spinodals and zones leave the plot through the bottom.
    T_triple = AS.PropsSI("Ttriple")
    if config.thermoplot_settings["diagram_type"] == "TS":
        T_lo = max(config.thermoplot_settings["T_range"][0], T_triple)
    elif config.thermoplot_settings["diagram_type"] == "PH":
        T_lo = T_triple

    # control points of temperature up to, but excluding, the critical point. Both spinodals end on the saturation dome in the critical point, which is
    # appended at the end.
    T_crit = AS.PropsSI("Tcrit")
    T_cp = np.linspace(T_lo, T_crit, config.thermoplot_settings["n_pts"])[:-1]

    # saturated vapour and liquid densities at the control points. These bound the density range in which the spinodals are searched.
    rho_sat_vapour = AS.PropsSI("D", "T", T_cp, "Q", np.ones(T_cp.shape))
    rho_sat_liquid = AS.PropsSI("D", "T", T_cp, "Q", np.zeros(T_cp.shape))

    # for each control temperature, find the spinodal densities from the sign changes of (dp/drho)_T.
    n_rho = 200
    rho_spinodal_vapour = np.full(T_cp.shape, np.nan)
    rho_spinodal_liquid = np.full(T_cp.shape, np.nan)
    for k, T in enumerate(T_cp):
        # evaluate (dp/drho)_T on a grid of densities from saturated vapour to saturated liquid, and mark the unstable points.
        rho = np.linspace(rho_sat_vapour[k], rho_sat_liquid[k], n_rho)
        dpdrho = AS.PropsSI("d(P)/d(D)|T", "T", np.full(n_rho, T), "D", rho)
        unstable = dpdrho <= 0

        # skip the control point if no unstable region is found, or if the saturated states themselves seem unstable (failed evaluation).
        if not unstable.any() or unstable[0] or unstable[-1]:
            continue

        # first unstable point seen from the vapour side (i), and first unstable point seen from the liquid side (j).
        i = np.argmax(unstable)
        j = n_rho - 1 - np.argmax(unstable[::-1])

        # locate (dp/drho)_T = 0 by linear interpolation between the last stable and the first unstable point.
        rho_spinodal_vapour[k] = np.interp(0, [dpdrho[i], dpdrho[i-1]], [rho[i], rho[i-1]])
        rho_spinodal_liquid[k] = np.interp(0, [dpdrho[j], dpdrho[j+1]], [rho[j], rho[j+1]])

    # evaluate the diagram coordinates of the spinodals. The phase is imposed ("T|gas", "T|liquid"), such that the equation of state is evaluated at the
    # metastable state itself. Without it, CoolProp would return the properties of the two-phase mixture at the same temperature and density.
    spinodal_vapour_coords = np.column_stack((AS.PropsSI(dv_type, "T|gas", T_cp, "D", rho_spinodal_vapour),
                                              AS.PropsSI(iv_type, "T|gas", T_cp, "D", rho_spinodal_vapour)))
    spinodal_liquid_coords = np.column_stack((AS.PropsSI(dv_type, "T|liquid", T_cp, "D", rho_spinodal_liquid),
                                              AS.PropsSI(iv_type, "T|liquid", T_cp, "D", rho_spinodal_liquid)))

    # evaluate the saturation lines at the same control points, which bound the metastable zones on the other side.
    saturation_vapour_coords = np.column_stack((AS.PropsSI(dv_type, "T", T_cp, "Q", np.ones(T_cp.shape)),
                                                AS.PropsSI(iv_type, "T", T_cp, "Q", np.ones(T_cp.shape))))
    saturation_liquid_coords = np.column_stack((AS.PropsSI(dv_type, "T", T_cp, "Q", np.zeros(T_cp.shape)),
                                                AS.PropsSI(iv_type, "T", T_cp, "Q", np.zeros(T_cp.shape))))

    # append the critical point to the spinodals, and remove the control points at which the evaluation failed.
    crit_coords = extract_critical_point(config, AS)
    spinodal_vapour_coords = np.concatenate([spinodal_vapour_coords, crit_coords])
    spinodal_liquid_coords = np.concatenate([spinodal_liquid_coords, crit_coords])
    spinodal_vapour_coords = spinodal_vapour_coords[np.isfinite(spinodal_vapour_coords).all(axis=1)]
    spinodal_liquid_coords = spinodal_liquid_coords[np.isfinite(spinodal_liquid_coords).all(axis=1)]

    # On a PH diagram, the liquid spinodal reaches negative pressures (liquid under tension) at low temperatures, which a logarithmic pressure axis cannot
    # show. These points are placed below the plot window instead, such that the liquid spinodal and its zone leave the plot through the bottom.
    if config.thermoplot_settings["diagram_type"] == "PH":
        p_below_plot = config.thermoplot_settings["P_range"][0] / 10
        spinodal_liquid_coords[:, 1] = np.maximum(spinodal_liquid_coords[:, 1], p_below_plot)

    # combine into closed polygons: up the saturation line to the critical point, and back down along the spinodal.
    superheated_liquid_zone = np.concatenate([saturation_liquid_coords, spinodal_liquid_coords[::-1]])
    supersaturated_vapour_zone = np.concatenate([saturation_vapour_coords, spinodal_vapour_coords[::-1]])
    superheated_liquid_zone = superheated_liquid_zone[np.isfinite(superheated_liquid_zone).all(axis=1)]
    supersaturated_vapour_zone = supersaturated_vapour_zone[np.isfinite(supersaturated_vapour_zone).all(axis=1)]

    return spinodal_liquid_coords, spinodal_vapour_coords, superheated_liquid_zone, supersaturated_vapour_zone



def construct_quality_isolines(config: type[Config], AS: type[CoolPropAbstractState], n_iq_lines: float) -> np.ndarray:
    """
    Constructs quality isolines by evaluating the quality isoline at control points of the independent variable. The quality isolines are returned as a list of dictionaries 
    containing the isoline value and coordinates.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.
    n_iq_lines: int
        Number of quality isolines to construct. Quality isolines are constructed for quality values between 0 and 1, so the quality values at which to construct the isolines are 
        determined by dividing the range [0,1] into n_iq_lines evenly spaced intervals.

    Returns
    -------
    quality_isolines_data: list[dict]
        List of dictionaries containing the isoline data, including the "coords" key with the isoline coordinates.
    """
    # independent variable is the vertical axis variable in the diagram. This is necessary to obtain determinate thdy pairs. 
    iv_type = config.thermoplot_settings["diagram_type"][0]
    dv_type = config.thermoplot_settings["diagram_type"][-1]

    # extract independent variable range and get control points of iv at which to evaluate isoline.
    # dome extends only to critical point, so place that as upper bound.
    iv_range = copy.deepcopy(config.thermoplot_settings[f"{iv_type}_range"])
    iv_crit = AS.PropsSI(f"{iv_type}crit")
    iv_range[1] = min(iv_range[1], iv_crit)

    if config.thermoplot_settings["diagram_type"] == "TS":
        iv_cp = np.linspace(iv_range[0], iv_range[1], config.thermoplot_settings["n_pts"])
    elif config.thermoplot_settings["diagram_type"] == "PH":
        iv_cp = np.geomspace(iv_range[0], iv_range[1], config.thermoplot_settings["n_pts"])

    # instantiate quality isolines list
    quality_isolines_data = []

    # construct quality isolines. 
    for q in np.linspace(0, 1, n_iq_lines):
        # evaluate isoline at control points. 
        quality_arr = np.ones(iv_cp.shape) * q
        dv_vals = AS.PropsSI(dv_type, iv_type, iv_cp, "Q", quality_arr)

        # combine iv and dv into coordinate pairs and return
        quality_isolines_coords = np.column_stack((dv_vals, iv_cp))

        # store quality value and isoline in dictionary
        quality_isolines_data.append({"isoline_val": q, "coords": quality_isolines_coords})

    return quality_isolines_data



def _extend_to_frame(v: np.ndarray, finite: np.ndarray) -> np.ndarray:
    """
    Extends the mask of the isoline points inside the plot range with the first point beyond both ends of the visible part, if the thermodynamic library returned
    a value there. Matplotlib then clips the line exactly at the frame, instead of the line stopping at the last point inside the plot range. Points outside the
    plot range in between the two ends are not added.

    Arguments
    ---------
    v: np.ndarray
        Boolean mask of the isoline points inside the plot range.
    finite: np.ndarray
        Boolean mask of the isoline points for which the thermodynamic library returned a value.

    Returns
    -------
    v: np.ndarray
        The extended mask.
    """
    i = np.flatnonzero(v)
    if i.size:
        for j in (max(i[0] - 1, 0), min(i[-1] + 1, len(v) - 1)):
            v[j] = finite[j]
    return v



def construct_critical_isoline(config: type[Config], AS: type[CoolPropAbstractState], n_pts: int) -> np.ndarray:
    """
    Constructs the critical isoline by evaluating the critical isoline at control points of the independent variable. The critical isoline is returned as an array of coordinates.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.
    n_pts: int
        Number of control points at which to evaluate the critical isoline. The control points are evenly spaced between the lower bound of the independent variable range and the critical point.

    Returns
    -------
    critical_isoline_coords: np.ndarray
        Array of coordinates of the critical isoline.
    """
    # independent variable is the horizontal axis variable in the diagram. this is necessary as critical isoline reaches 0 slope
    iv_type = config.thermoplot_settings["diagram_type"][-1]
    dv_type = config.thermoplot_settings["diagram_type"][0]

    # Extract plot bounds
    iv_lo, iv_hi = config.thermoplot_settings[f"{iv_type}_range"]
    dv_lo, dv_hi = config.thermoplot_settings[f"{dv_type}_range"]

    # get critical isoline type
    if config.thermoplot_settings["diagram_type"] == "TS":
        critical_isoline_type = "P"
    elif config.thermoplot_settings["diagram_type"] == "PH":
        critical_isoline_type = "T"

    # extract independent variable range and get control points of iv at which to evaluate isoline.
    # dome extends only to critical point, so place that as upper bound.
    iv_range = copy.deepcopy(config.thermoplot_settings[f"{iv_type}_range"])
    iv_cp = np.linspace(iv_range[0], iv_range[1], n_pts)

    # get critical isoline value
    critical_isoline_val = AS.PropsSI(f"{critical_isoline_type}crit")

    # evaluate dv at control points for critical quality of 0.5
    critical_isoline_arr = np.ones(iv_cp.shape) * critical_isoline_val
    dv_vals = AS.PropsSI(dv_type, iv_type, iv_cp, critical_isoline_type, critical_isoline_arr)

    # only keep vals inside of plot range
    v = (np.isfinite(dv_vals) & (dv_vals >= dv_lo) & (dv_vals <= dv_hi) &
         (iv_cp >= iv_lo*0.99) & (iv_cp <= iv_hi*1.01))

    # also keep the first point beyond both ends of the visible part, such that the line reaches the frame. Points outside in between
    # are not kept: near the critical point, the (h, T) flash can return the other (very high pressure) root of the critical isotherm.
    v = _extend_to_frame(v, np.isfinite(dv_vals))

    # combine iv and dv into coordinate pairs and return
    critical_isoline_coords = np.column_stack((iv_cp[v], dv_vals[v]))

    return critical_isoline_coords





###########################################
# Isoline generation - TS
###########################################
def isobar_lines_ts(config: type[Config], AS: type[CoolPropAbstractState], n_lines: int):
    """
    Construction of isobars in TS diagram starts at the lowest possible isobar for which the pressure is still larger than the triple point pressure, and extends to 3 times the critical pressure. 
    This decision is arbitrary, but provides a good coverage of the fluid-vapour region of the phase diagram.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.
    n_lines: int
        Number of isobar lines to construct.

    Returns
    -------
    isobar_lines_data_ts: list[dict]
        List of dictionaries containing the isoline data, including the "coords" key with the isoline coordinates.
    """
    # extract plot limits specified by the user in the config file
    T_lo, T_hi = config.thermoplot_settings["T_range"]
    s_lo, s_hi = config.thermoplot_settings["S_range"]

    # compute critical and triple point pressure. Put lower bound of pressure to higher value than triple point pressure if the value does not exist (and if all else fails to 1e3)
    p_crit = AS.PropsSI("Pcrit")
    T_trip = AS.PropsSI("Ttriple")
    p_trip = AS.PropsSI("P", "T", T_trip*1.001, "Q", 0)
    p_lo_est = max(p_trip*1.1 if np.isfinite(p_trip) else 1e3, 1e3)

    # compute isobar magnitudes for which to calculate the pressure. 
    p_vals = np.geomspace(p_lo_est, p_crit*3.0, n_lines)

    # isobars will be evaluated at control points of temperature. This is not the "best" way to do this. the perfect way would be to construct a rough first draft using this method
    # and to refine it by sampling an interpolant, but that is far above the precision necessary for this tool. Also, this is not a viable method for building isobars inside of the saturation dome. 
    # which is handeled below
    T_sweep = np.linspace(T_lo,T_hi, config.thermoplot_settings["n_pts"])
    
    # Instantiate dictionary to store isobar lines data, which consists of the isobar iso value and the corresponding isoline coordinates.
    isobar_lines_data_ts = []

    # construct isobars. 
    for p in p_vals:

        # if isobar enters the critical dome...
        if p < p_crit:
            # ...we need a method to evaluate the nice horizontal, hence split up the construction of the isobar into three branches: subcooled, two-phase and superheated.
            # get the bounds first
            T_sat = AS.PropsSI("T", "P", p, "Q", 0)
            s_sat_l = AS.PropsSI("S", "P", p, "Q", 0)
            s_sat_v = AS.PropsSI("S", "P", p, "Q", 1)
            if not (np.isfinite(T_sat) and np.isfinite(s_sat_l) and np.isfinite(s_sat_v)):
                continue
            # Subcooled branch (T < T_sat)
            T_liq = T_sweep[T_sweep < T_sat]
            s_liq = np.array([AS.PropsSI("S", "P", p, "T", T) for T in T_liq])
            # Superheated branch (T > T_sat)
            T_vap = T_sweep[T_sweep > T_sat]
            s_vap = np.array([AS.PropsSI("S", "P", p, "T", T) for T in T_vap])
            # Two-phase horizontal bridge at T_sat
            s_2ph = np.linspace(s_sat_l, s_sat_v, 20)
            T_2ph = np.full(20, T_sat)
            # Stitch in physical order to avoid artificial loops/crossings.
            s_all = np.concatenate([s_liq, s_2ph, s_vap])
            T_all = np.concatenate([T_liq, T_2ph, T_vap])
        else:
            # Ignore separated building and simply use the temperature control points. This has high likelyhood of yielding a sloped isobar inside the saturation dome, however. 
            s_all = np.array([AS.PropsSI("S", "P", p, "T", T) for T in T_sweep])
            T_all = T_sweep

        # filter out any values that are not finite or outside of the plot range. The second should be ensured from the way the isoline is constructed, but it is a failsafe. 
        v = (np.isfinite(s_all) & (s_all >= s_lo) & (s_all <= s_hi) &
             (T_all >= T_lo*0.95) & (T_all <= T_hi*1.05))
        if v.sum() > 3:
            v = _extend_to_frame(v, np.isfinite(s_all))  # such that the line reaches the frame
            isobar_isoline_coords = np.column_stack((s_all[v], T_all[v]))
            isobar_lines_data_ts.append({"isoline_val": p,"coords": isobar_isoline_coords})
    return isobar_lines_data_ts


def isenthalp_lines_ts(config: type[Config], AS: type[CoolPropAbstractState], n_lines: int):
    """
    Construction of isenthalps in TS diagram is more complicated. First a grid is constructed entropy and temperature pairs. The enthalpy is evaluated at each of these pairs, and the 
    thermpdyanmic calls that yield a value (that are not outside of the thdy library's scope) are recorded. Based on the min and max value that is extractable within the plot range, 
    the isenthalp iso value range is constructed. The isenthalp is then constructed by evaluating the entropy and temperature from the isenthalp iso value and the isobar values that 
    are represetned on the plot, chosen arbitrarily, see isobar_lines_ts. 

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.
    n_lines: int
        Number of isenthalp lines to construct.

    Returns
    -------
    isenthalp_lines_data_ts: list[dict]
        List of dictionaries containing the isoline data, including the "coords" key with the isoline coordinates.
    """
    # Extract plot limits specified by the user in the config file
    T_lo, T_hi = config.thermoplot_settings["T_range"]
    s_lo, s_hi = config.thermoplot_settings["S_range"]

    # Sample enthalpy at a grid of entropy and temperature values within the plot range to find the min and max enthalpy that can be extracted within the plot range. 
    h_samples = []
    for s in np.linspace(s_lo, s_hi, 6):
        for T in np.linspace(T_lo, T_hi, 6):
            try:
                h_samples.append(AS.PropsSI("H", "T", T, "S", s))
            except:
                h_samples.append(np.nan)
    h_samples = [h for h in h_samples if np.isfinite(h)]
    if not h_samples:
        return []
    
    # create isenthalp iso values from the maximum range of enthalpy values visible in the plot ranges specified. 
    h_vals  = np.linspace(min(h_samples)*0.95, max(h_samples)*1.05, n_lines)

    # Compute isobar isoline magnitudes in similar manner to isobar_lines_ts. 
    p_crit  = AS.PropsSI("Pcrit")
    p_arr   = np.geomspace(p_crit*3.0, 1e3, config.thermoplot_settings["n_pts"])

    # instantiate list to store isenthalp lines data, which consists of the isenthalp iso value and the corresponding isoline coordinates.
    isenthalp_lines_data_ts = []

    # for each of the visible isenthalps, compute the T, S pairs at each of the isobar values for that enthalpy value. 
    for h in h_vals:
        s_arr = np.array([AS.PropsSI("S", "P", p, "H", h) for p in p_arr])
        T_arr = np.array([AS.PropsSI("T", "P", p, "H", h) for p in p_arr])
        # filter out any values that are not finite or outside of the plot range. 
        v = (np.isfinite(s_arr) & np.isfinite(T_arr) &
             (s_arr >= s_lo) & (s_arr <= s_hi) &
             (T_arr >= T_lo*0.99) & (T_arr <= T_hi*1.01))
        if v.sum() > 3:
            v = _extend_to_frame(v, np.isfinite(s_arr) & np.isfinite(T_arr))  # such that the line reaches the frame
            isenthalp_isoline_coords = np.column_stack((s_arr[v], T_arr[v]))
            isenthalp_lines_data_ts.append({"isoline_val": h,"coords": isenthalp_isoline_coords})

    return isenthalp_lines_data_ts





###########################################
# Isoline generation - PH
###########################################
def isotherm_lines_ph(config: type[Config], AS: type[CoolPropAbstractState], n_lines: int):
    """
    Construction of isotherms in PH diagram is similar to the construction of isobars in TS diagram. Starts at the lowest possible isotherm for which the temperature is still larger 
    than the triple point temperature, and extends to 1.5 times the critical temperature. This decision is arbitrary, but provides a good coverage of the fluid-vapour region of the phase diagram.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py. See file for more information.
    n_lines: int
        Number of isotherm lines to construct.

    Returns
    -------
    isotherm_lines_data_ph: list[dict]
        List of dictionaries containing the isoline data, including the "coords" key with the isoline coordinates.
    """
    # extract plot limits specified by the user in the config file
    p_lo, p_hi = config.thermoplot_settings["P_range"]
    h_lo, h_hi = config.thermoplot_settings["H_range"]

    # compute critical and triple point temperature. Put lower bound of temperature to higher value than triple point temperature if the value does not exist (and if all else fails to 300K)
    T_crit = AS.PropsSI("Tcrit")
    T_trip = AS.PropsSI("Ttriple", "T", 300, "Q", 1)

    # compute isotherm magnitudes for which to calculate the pressure.
    T_vals = np.linspace(T_trip*1.05, T_crit*1.5, n_lines)

    # isotherms will be evaluated at control points of pressure. This is not the "best" way to do this. the perfect way would be to construct a rough first draft using this method
    # and to refine it by sampling an interpolant, but that is far above the precision necessary for this tool. Also, this is not a viable method for building isotherms inside of the saturation dome.
    # which is handeled below.
    p_arr  = np.geomspace(max(p_lo*0.5, 1e3), p_hi*1.5, config.thermoplot_settings["n_pts"])

    # Instantiate list to store isotherm lines data, which consists of the isotherm iso value and the corresponding isoline coordinates.
    isotherm_lines_data_ph = []

    # construct isotherms.
    for T in T_vals:
        # if isotherm enters the critical dome...
        if T < T_crit:
            # ...we need a method to evaluate the nice horizontal, hence split up the construction of the isotherm into three branches: subcooled, two-phase and superheated.
            # get the bounds first
            p_sat = AS.PropsSI("P", "T", T, "Q", 0)
            h_sat_l = AS.PropsSI("H", "T", T, "Q", 0)
            h_sat_v = AS.PropsSI("H", "T", T, "Q", 1)
            if not (np.isfinite(p_sat) and np.isfinite(h_sat_l) and np.isfinite(h_sat_v)):
                continue
            # Liquid branch (p > p_sat)
            p_liq = p_arr[p_arr > p_sat]
            h_liq = np.array([AS.PropsSI("H", "P", p, "T", T) for p in p_liq])
            # Vapour branch (p < p_sat)
            p_vap = p_arr[p_arr < p_sat]
            h_vap = np.array([AS.PropsSI("H", "P", p, "T", T) for p in p_vap])
            # Two-phase horizontal bridge at p_sat
            h_2ph = np.linspace(h_sat_l, h_sat_v, 20)
            p_2ph = np.full(20, p_sat)
            # Stitch: liquid (high→p_sat) → bridge → vapour (p_sat→low)
            h_all = np.concatenate([h_liq[::-1], h_2ph, h_vap[::-1]])
            p_all = np.concatenate([p_liq[::-1], p_2ph, p_vap[::-1]])
        else:
            # Ignore separated building and simply use the pressure control points. This has high likelyhood of yielding a sloped isotherm inside the saturation dome, however.
            p_arr = p_arr[::-1]
            h_all = np.array([AS.PropsSI("H", "P", p, "T", T) for p in p_arr])
            p_all = p_arr

        # filter out any values that are not finite or outside of the plot range. The second should be ensured from the way the isoline is constructed, but it is a failsafe.
        v = (np.isfinite(h_all) &
             (h_all >= h_lo) & (h_all <= h_hi) &
             (p_all >= p_lo*0.9) & (p_all <= p_hi*1.1))
        if v.sum() > 3:
            v = _extend_to_frame(v, np.isfinite(h_all))  # such that the line reaches the frame
            isotherm_isoline_coords = np.column_stack((h_all[v], p_all[v]))
            isotherm_lines_data_ph.append({"isoline_val": T,"coords": isotherm_isoline_coords})
    return isotherm_lines_data_ph


def isentrop_lines_ph(config: type[Config], AS: type[CoolPropAbstractState], n_lines: int):
    """
    Construction of isentropes in PH diagram is similar to the construction of isenthalps in TS diagram. First a grid is constructed of enthalpy and pressure pairs. The entropy is 
    evaluated at each of these pairs, and the thermpdyanmic calls that yield a value (that are not outside of the thdy library's scope) are recorded. Based on the min and max value
    that is extractable within the plot range, the isentrop iso value range is constructed. The isentrop is then constructed by evaluating the enthalpy and pressure from the isentrop 
    iso value and the isobar values that are represetned on the plot. This part is different from the isenthalps construction.

    Arguments
    ---------
    config: Config
        Configuration object containing thermoplot settings, extracted from a .ini file. For more information please refer to config.py
    AS: CoolPropAbstractState
        Abstract state object for property calculations. Created in coolprop_interface.py
    n_lines: int
        Number of isentrop lines to construct.

    Returns
    -------
    isentrop_lines_data_ph: list[dict]
        List of dictionaries containing the isoline data, including the "coords" key with the isoline coordinates.
    """
    # Extract plot limits specified by the user in the config file
    p_lo, p_hi = config.thermoplot_settings["P_range"]
    h_lo, h_hi = config.thermoplot_settings["H_range"]

    # Sample entropy at a grid of enthalpy and pressure values within the plot range to find the min and max entropy that can be extracted within the plot range.
    s_samples = []
    for h in np.linspace(h_lo, h_hi, 6):
        for p in np.geomspace(max(p_lo, 1e3), p_hi, 6):
            s_samples.append(AS.PropsSI("S", "P", p, "H", h))
    s_samples = [s for s in s_samples if np.isfinite(s)]
    if not s_samples:
        return []
    
    # create isentrop iso values from the maximum range of entropy values visible in the plot ranges specified.
    s_vals = np.linspace(min(s_samples), max(s_samples), n_lines)

    # Compute isobar isoline magnitudes. Compute a little bit outside of the plot to allow the isolines to extend a little bit outside of the plot, which looks better.
    p_arr  = np.geomspace(max(p_lo*0.5, 1e3), p_hi*1.5, config.thermoplot_settings["n_pts"])

    # instantiate list to store isentrop lines data, which consists of the isentrop iso value and the corresponding isoline coordinates.
    isentrop_lines_data_ph = []

    # for each of the visible isentrops, compute the enthalpy and pressure pairs at each of the isobar values for that entropy value.
    for sv in s_vals:
        h_arr = np.array([AS.PropsSI("H", "P", p, "S", sv) for p in p_arr])

        # filter out any values that are not finite or outside of the plot range. 
        v = (np.isfinite(h_arr) &
             (h_arr >= h_lo) & (h_arr <= h_hi) &
             (p_arr >= p_lo*0.9) & (p_arr <= p_hi*1.1))
        if v.sum() > 3:
            v = _extend_to_frame(v, np.isfinite(h_arr))  # such that the line reaches the frame
            isentrop_isoline_coords = np.column_stack((h_arr[v], p_arr[v]))
            isentrop_lines_data_ph.append({"isoline_val": sv,"coords": isentrop_isoline_coords})
    return isentrop_lines_data_ph