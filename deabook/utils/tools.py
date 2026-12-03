# import dependencies
from re import compile
import ast
from os import environ
import numpy as np
import pandas as pd
import pyomo.environ as pyo
from pyomo.opt import SolverFactory, SolverManagerFactory, check_available_solvers
from ..constant import CET_ADDI, CET_MULT, CET_Model_Categories, OPT_LOCAL, OPT_DEFAULT, RTS_CRS
__email_re = compile(r'([^@]+@[^@]+\.[a-zA-Z0-9]+)$')
from deabook.constant import FUN_PROD, OPT_LOCAL,RTS_VRS1, RTS_VRS2, CET_ADDI, CET_MULT

def get_remote_solvers():
    import pyomo.neos.kestrel
    kestrel = pyomo.neos.kestrel.kestrelAMPL()
    return list(
        set(
            [
                name.split(":")[0].lower()
                for name in kestrel.solvers()
            ]
        )
    )

def check_remote_solver(solver="mosek"):
    solver_list = get_remote_solvers()
    return bool(solver in solver_list)

def check_local_solver(solver="mosek"):
    return bool(check_available_solvers(solver))


def set_neos_email(address):
    """pass email address to NEOS server

    Args:
        address (String): your own vaild email address.
    """
    if address == OPT_LOCAL:
        print("Optimizing locally.")
        return False
    if not __email_re.match(address):
        raise ValueError("Invalid email address.")
    environ['NEOS_EMAIL'] = address
    return True

def optimize_model4(model, ind, solver=OPT_DEFAULT):
    if solver is not OPT_DEFAULT:
        assert_solver_available_locally(solver)

    solver_instance = SolverFactory(solver)
    # print("Estimating dmu{} locally with {} solver.".format(
    #     ind, solver), flush=True)
    return str(solver_instance.solve(model, tee=False)), 1


def optimize_model2(model, actual_index, use_neos, cet, solver=OPT_DEFAULT):
    """
    Optimizes a single Pyomo model for a specific DMU, handling solver selection
    based on CET type and NEOS configuration.

    Args:
        model (ConcreteModel): The Pyomo model for the current DMU.
        actual_index: The original data index of the current DMU being optimized.
                      Used for logging/messages.
        use_neos (bool): False for locally.
        cet (str): Model category ('additive' or 'multiplicative').
        solver (string): The name of the solver to use. Defaults to OPT_DEFAULT.

    Returns:
        tuple: (problem_status_str, optimization_status_str)
               problem_status_str (str): String representation of the problem status
                                         (e.g., 'optimal', 'infeasible', 'error').
               optimization_status_str (str): String representation of the solver status
                                            (e.g., 'optimal', 'feasible', 'aborted', 'error').
    """
    chosen_solver_name = solver

    # Call set_neos_email first, as in the original function
    # This function's return value determines the local/remote branch

    try:
        if not use_neos: # Local solving branch
            if chosen_solver_name is not OPT_DEFAULT:
                 # Assert local availability only if a specific solver is requested
                 assert_solver_available_locally(chosen_solver_name)
            elif cet == CET_ADDI:
                chosen_solver_name = "mosek"
            elif cet == CET_MULT:
                # Original function raised an error here for local multiplicative
                raise ValueError(
                    "Please specify the solver for optimizing multiplicative model locally.")

            # print(f"DMU {actual_index}: Estimating the {CET_Model_Categories.get(cet, 'unknown model type')} locally with {chosen_solver_name} solver.", flush=True)

            # Get the solver instance for local execution
            solver_instance = SolverFactory(chosen_solver_name)

            # Check if SolverFactory successfully loaded a solver instance
            if solver_instance is None:
                 raise RuntimeError(f"Local solver '{chosen_solver_name}' not found or not available.")

            # Solve the model locally
            results = solver_instance.solve(model, tee=False) # No 'opt' argument for local solve generally

        else: # Remote (NEOS) solving branch
            if chosen_solver_name is OPT_DEFAULT:
                if cet is CET_ADDI:
                    chosen_solver_name = "mosek"
                elif cet == CET_MULT:
                    chosen_solver_name = "knitro"
                # If solver is not OPT_DEFAULT, the provided solver name is used for NEOS too.

            # print(f"DMU {actual_index}: Estimating the {CET_Model_Categories.get(cet, 'unknown model type')} remotely with {chosen_solver_name} solver via NEOS.", flush=True)

            # Get the solver instance for NEOS execution
            solver_instance = SolverFactory(chosen_solver_name)

            # Check if SolverFactory successfully loaded a solver instance
            if solver_instance is None:
                 raise RuntimeError(f"Remote solver '{chosen_solver_name}' not found or not available via NEOS.")


            # Solve the model remotely via NEOS
            # Pass the solver name via 'opt' argument for NEOS
            results = solver_instance.solve(model, tee=False, opt=chosen_solver_name)

        # --- Common logic after solving ---

        # Check if the solver returned a valid results object
        if results is None or not hasattr(results, 'Problem') or not hasattr(results, 'Solver'):
             raise RuntimeError("Solver did not return a valid results object or results format is unexpected.")

        optimization_status = results.Solver.status

        # Convert Pyomo status enums to string names
        # Use .name attribute if the status object is not None
        optimization_status_str = optimization_status.name if optimization_status else "Unknown"

        # print(f"DMU {actual_index} status:  Solver='{optimization_status_str}'", flush=True)

        return optimization_status_str

    except ValueError as ve:
        # Catch specific ValueErrors raised (like the multiplicative local solver requirement)
        print(f"DMU {actual_index}: Configuration Error - {ve}", flush=True)
        return "config_error", "config_error" # Custom status for configuration problems
    except Exception as e:
        # Catch any other exceptions during the solving process
        print(f"DMU {actual_index}: Error during optimization - {e}", flush=True)
        # Return specific error strings to indicate failure
        return "solve_error", "solve_error" # Using custom status for solve errors




def optimize_model(model, email, cet, solver=OPT_DEFAULT):
    """Return the legacy success tuple only after an optimal solve."""
    from ..core import SolverConfig, solve_pyomo_model

    if cet == CET_MULT and solver is OPT_DEFAULT:
        if email == OPT_LOCAL:
            raise ValueError("Please specify the solver for optimizing multiplicative model locally.")
        solver = "knitro"
    outcome = solve_pyomo_model(model, SolverConfig(solver=solver, email=email), strict=True)
    return outcome.raw, 1


def assert_unique_index(data):
    """Reject ambiguous row labels before constructing per-observation models."""
    if not isinstance(data, pd.DataFrame):
        raise TypeError("dataframe/data must be a pandas.DataFrame.")
    if not data.index.is_unique:
        raise ValueError("DataFrame index must be unique; reset_index(drop=True) before fitting.")





def optimize_model3(model, solver=OPT_DEFAULT):
    if solver is not OPT_DEFAULT:
        assert_solver_available_locally(solver)

    solver_instance = SolverFactory(solver)
    # print("Estimating dmu{} locally with {} solver.".format(
    #     ind, solver), flush=True)
    return str(solver_instance.solve(model, tee=False)), 1

# def optimize_model(model, email, cet, solver=OPT_DEFAULT):
#     if not set_neos_email(email):
#         if solver is not OPT_DEFAULT:
#             assert_solver_available_locally(solver)
#         elif cet == CET_ADDI:
#             solver = "mosek"
#         elif cet == CET_MULT:
#             raise ValueError(
#                 "Please specify the solver for optimizing multiplicative model locally.")
#         solver_instance = SolverFactory(solver )
#         print("Estimating the {} locally with {} solver.".format(
#             CET_Model_Categories[cet], solver), flush=True)
#         return solver_instance.solve(model, tee=False ), 1
#     else:
#         if solver is OPT_DEFAULT and cet is CET_ADDI:
#             solver = "mosek"
#         elif solver is OPT_DEFAULT and cet == CET_MULT:
#             solver = "knitro"
#         solver_instance = SolverFactory(solver )
#         print("Estimating the {} remotely with {} solver.".format(
#             CET_Model_Categories[cet], solver), flush=True)
#         return solver_instance.solve(model, tee=False , opt=solver), 1


def trans_list(li):
    if hasattr(li, "to_numpy"):
        return li.to_numpy().tolist()
    if type(li) == list:
        return li
    return li.tolist()


def to_1d_list(li):
    if type(li) == int or type(li) == float:
        return [li]
    if type(li[0]) == list:
        rl = []
        for i in range(len(li)):
            rl.append(li[i][0])
        return rl
    return li


def to_2d_list(li):
    if type(li[0]) != list:
        rl = []
        for value in li:
            rl.append([value])
        return rl
    return li


def assert_valid_basic_data(y, x, z=None):
    y = trans_list(y)
    x = trans_list(x)

    y = to_1d_list(y)
    x = to_2d_list(x)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if len(y_shape) == 2 and y_shape[1] != 1:
        raise ValueError(
            "The multidimensional output data is supported by direciontal based models.")

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    return y, x, z

def assert_DEA(data, sent, gy, gx,evalindex,refindex):

    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        print(evalindex)
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        data_base= data.loc[data[varname1].isin(varvalue1)]
    else:
        data_base= data
    data_index = data_base.index
    if type(refindex) != type(None):
        varname = refindex.split('=')[0]
        varvalue = ast.literal_eval(refindex.split('=')[1])

        data_ref = data.loc[data[varname].isin(varvalue)]
    else:
        data_ref = data

    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')

    x = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in outputvars])
    xref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in inputvars])
    yref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in outputvars])

    y, x, yref, xref, gy, gx = assert_DEA1(y, x, yref, xref, gy, gx)
    return y, x, yref, xref, gy, gx,data_index

def assert_DEA1(y, x, yref, xref, gy, gx):
    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    print(gx,"#############")
    if sum(gx)>=1 and sum(gy)>=1:
        raise ValueError(
            "gy and gx can not be bigger than 1 together.")

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    yref = trans_list(yref)
    xref = trans_list(xref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")

    return y, x, yref, xref, gy, gx


def assert_DEA_with_indices(data, sent, gy, gx, evalindex, refindex):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y"
        gy (list): Output distance vector.
        gx (list): Input distance vector.
        evalindex (str, optional): Filter for evaluated DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).
        refindex (str, optional): Filter for reference DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).

    Returns:
        tuple: (y, x, yref, xref, gy, gx, evaluated_data_index, reference_data_index)
               y, x: numpy arrays for evaluated outputs and inputs.
               yref, xref: numpy arrays for reference outputs and inputs.
               gy, gx: Processed gy and gx lists.
               evaluated_data_index: List of original index labels for evaluated DMUs.
               reference_data_index: List of original index labels for reference DMUs.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """
    assert_unique_index(data)
    # 1. Filter data based on evalindex to get evaluated DMUs
    if evalindex is not None:
        parts = evalindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'evalindex' format. Expected 'varname=value'")
        varname1 = parts[0].strip()
        try:
            varvalue1 = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'evalindex': {parts[1].strip()}")

        # Ensure varvalue1 is iterable for isin
        if not isinstance(varvalue1, (list, tuple, set)):
             varvalue1 = [varvalue1]

        if varname1 not in data.columns:
             raise ValueError(f"Variable '{varname1}' specified in 'evalindex' not found in data columns.")

        # Use .loc for filtering and .copy() to avoid potential SettingWithCopyWarning
        data_base = data.loc[data[varname1].isin(varvalue1)].copy()
    else:
        data_base = data.copy() # Use .copy() for default case too

    if data_base.empty:
         raise ValueError("Filtering with 'evalindex' resulted in an empty dataset for evaluated DMUs.")

    # Store evaluated DMU indices (original index labels)
    evaluated_data_index = data_base.index.tolist()


    # 2. Filter data based on refindex to get reference DMUs
    if refindex is not None:
        parts = refindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'refindex' format. Expected 'varname=value'")
        varname = parts[0].strip()
        try:
            varvalue = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'refindex': {parts[1].strip()}")

        # Ensure varvalue is iterable for isin
        if not isinstance(varvalue, (list, tuple, set)):
             varvalue = [varvalue]

        if varname not in data.columns:
             raise ValueError(f"Variable '{varname}' specified in 'refindex' not found in data columns.")

        # Use .loc for filtering and .copy()
        data_ref = data.loc[data[varname].isin(varvalue)].copy()
    else:
        data_ref = data.copy() # Use .copy() for default case too

    if data_ref.empty:
         raise ValueError("Filtering with 'refindex' resulted in an empty dataset for reference DMUs.")

    # Store reference DMU indices (original index labels)
    reference_data_index = data_ref.index.tolist()


    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].split(':')[0].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")

    # 4. Extract data into numpy arrays
    # Use .values to get underlying numpy array from pandas Series/DataFrame column
    try:
        x = np.column_stack([data_base[selected].values for selected in inputvars])
        y = np.column_stack([data_base[selected].values for selected in outputvars])
        xref = np.column_stack([data_ref[selected].values for selected in inputvars])
        yref = np.column_stack([data_ref[selected].values for selected in outputvars])
    except KeyError as e:
         # This should ideally be caught by the check above, but as a safeguard
         raise ValueError(f"Error extracting data for variables: {e}")
    except Exception as e:
         # Catch other potential errors during numpy array creation
         raise ValueError(f"An error occurred during data extraction: {e}")


    # 5. Process gy, gx and perform validation checks (replicating assert_DEA1 logic)
    # Apply list transformations as in assert_DEA1 before checks
    # Ensure tools module and these functions are available
    try:
        y_list = to_2d_list(trans_list(y))
        x_list = to_2d_list(trans_list(x))
        yref_list = to_2d_list(trans_list(yref))
        xref_list = to_2d_list(trans_list(xref))
        gy_list = to_1d_list(gy)
        gx_list = to_1d_list(gx)
    except NameError:
        raise NameError("Helper functions (trans_list, to_2d_list, to_1d_list) from tools module are required but not found.")
    except Exception as e:
        raise RuntimeError(f"Error during data list transformation: {e}")


    # Now perform the checks using the list representations (as in original assert_DEA1)
    y_shape = np.asarray(y_list).shape # Use np.asarray to get shape like assert_DEA1
    x_shape = np.asarray(x_list).shape
    yref_shape = np.asarray(yref_list).shape
    xref_shape = np.asarray(xref_list).shape


    # Check number of DMUs match for evaluated set
    if y_shape[0] != x_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and inputs ({x_shape[0]}).")

    # Check number of DMUs match for reference set
    if yref_shape[0] != xref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and inputs ({xref_shape[0]}).")

    # Check number of variables match between evaluated and reference sets
    if yref_shape[1] != y_shape[1]:
        raise ValueError(f"Number of outputs differs between evaluated ({y_shape[1]}) and reference ({yref_shape[1]}) sets.")
    if xref_shape[1] != x_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({x_shape[1]}) and reference ({xref_shape[1]}) sets.")

    # Optional: Check if gx/gy lengths match variable counts if orientation is active
    # Note: Original assert_DEA1 didn't strictly enforce this, but it's good practice.
    # The code in the first DEA class *assumes* gx[j] and gy[k] exist.
    # Let's add these checks.
    if sum(gx_list) >= 1 and len(gx_list) != x.shape[1]:
         raise ValueError(f"Length of gx ({len(gx_list)}) must match the number of inputs ({x.shape[1]}) when input orientation is used.")
    if sum(gy_list) >= 1 and len(gy_list) != y.shape[1]:
         raise ValueError(f"Length of gy ({len(gy_list)}) must match the number of outputs ({y.shape[1]}) when output orientation is used.")


    # 6. Return processed numpy arrays and the original index lists
    # We return the numpy arrays (y, x, yref, xref) as they are suitable for numerical
    # processing in Pyomo, and the shapes have been validated against the list shapes.
    # We return the processed lists for gy and gx.
    return y, x, yref, xref, gy_list, gx_list, evaluated_data_index, reference_data_index




def assert_MQDEA(data, sent, gy, gx):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y"
        gy (list): Output distance vector.
        gx (list): Input distance vector.

    Returns:
        tuple: (gy, gx)
               y, x: numpy arrays for evaluated outputs and inputs.
               yref, xref: numpy arrays for reference outputs and inputs.
               gy, gx: Processed gy and gx lists.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """

    gy_list = to_1d_list(gy)
    gx_list = to_1d_list(gx)

    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].split(':')[0].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")


    return gy_list, gx_list, inputvars,outputvars



def assert_MQDEAweak(data, sent, gy, gx, gb):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y"
        gy (list): Output distance vector.
        gx (list): Input distance vector.
        gb (list): Undesirable output distance vector.

    Returns:
        tuple: (gy, gx, gb)
               y, x, b: numpy arrays for evaluated outputs, inputs and undesirable outputs.
               yref, xref, bref: numpy arrays for reference outputs, inputs and undesirable outputs.
               gy, gx, gb: Processed gy, gx and gb lists.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """

    gy_list = to_1d_list(gy)
    gx_list = to_1d_list(gx)
    gb_list = to_1d_list(gb)

    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].split(':')[0].strip()
    unoutput_part = parts[1].split(':')[1].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')
    unoutputvars = unoutput_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars + unoutputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")


    return gy_list, gx_list, gb_list, inputvars,outputvars,unoutputvars


def assert_valid_mupltiple_y_data(y, x):
    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")
    return y, x


def assert_DEAweak(data, sent, gy, gx, gb, evalindex, refindex):
    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        print(evalindex)
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        data_base= data.loc[data[varname1].isin(varvalue1)]
    else:
        data_base= data

    if type(refindex) != type(None):
        varname = refindex.split('=')[0]
        varvalue = ast.literal_eval(refindex.split('=')[1])

        data_ref = data.loc[data[varname].isin(varvalue)]
    else:
        data_ref = data

    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    x = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in outputvars])
    b = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in unoutputvars])

    xref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in inputvars])
    yref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in outputvars])
    bref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in unoutputvars])

    y, x, b,  gy, gx, gb, yref, xref, bref = assert_DEAweak1(y, x, b, gy, gx, gb, yref, xref, bref)

    return y, x, b,  gy, gx, gb, yref, xref, bref

def assert_DEAweak1(y, x, b, gy, gx, gb, yref, xref, bref):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)
    print(gx,"#############")
    if (sum(gx)>=1 and sum(gy)>=1) or (sum(gx)>=1 and sum(gb)>=1) or (sum(gy)>=1 and sum(gb)>=1):
        raise ValueError(
            "gy, gx and gb can not be bigger than 1 together.")


    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")
    if y_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in b and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if b_shape[1] != len(gb):
        raise ValueError("Number of inputs must be the same in b and gb.")

    yref = trans_list(yref)
    xref = trans_list(xref)
    bref = trans_list(bref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)
    bref = to_2d_list(bref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape
    bref_shape = np.asarray(bref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")


    return y, x, b,yref, xref, bref,gy, gx, gb


def assert_DEAweak_with_indices(data, sent, gy, gx,gb, evalindex, refindex):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y:CO2"
        gy (list): Output distance vector.
        gx (list): Input distance vector.
        gb (list): Input distance vector.
        evalindex (str, optional): Filter for evaluated DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).
        refindex (str, optional): Filter for reference DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).

    Returns:
        tuple: (y, x, yref, xref, gy, gx, evaluated_data_index, reference_data_index)
               y, x: numpy arrays for evaluated outputs and inputs.
               yref, xref: numpy arrays for reference outputs and inputs.
               gy, gx: Processed gy and gx lists.
               evaluated_data_index: List of original index labels for evaluated DMUs.
               reference_data_index: List of original index labels for reference DMUs.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """
    assert_unique_index(data)
    # 1. Filter data based on evalindex to get evaluated DMUs
    if evalindex is not None:
        parts = evalindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'evalindex' format. Expected 'varname=value'")
        varname1 = parts[0].strip()
        try:
            varvalue1 = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'evalindex': {parts[1].strip()}")

        # Ensure varvalue1 is iterable for isin
        if not isinstance(varvalue1, (list, tuple, set)):
             varvalue1 = [varvalue1]

        if varname1 not in data.columns:
             raise ValueError(f"Variable '{varname1}' specified in 'evalindex' not found in data columns.")

        # Use .loc for filtering and .copy() to avoid potential SettingWithCopyWarning
        data_base = data.loc[data[varname1].isin(varvalue1)].copy()
    else:
        data_base = data.copy() # Use .copy() for default case too

    if data_base.empty:
         raise ValueError("Filtering with 'evalindex' resulted in an empty dataset for evaluated DMUs.")

    # Store evaluated DMU indices (original index labels)
    evaluated_data_index = data_base.index.tolist()


    # 2. Filter data based on refindex to get reference DMUs
    if refindex is not None:
        parts = refindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'refindex' format. Expected 'varname=value'")
        varname = parts[0].strip()
        try:
            varvalue = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'refindex': {parts[1].strip()}")

        # Ensure varvalue is iterable for isin
        if not isinstance(varvalue, (list, tuple, set)):
             varvalue = [varvalue]

        if varname not in data.columns:
             raise ValueError(f"Variable '{varname}' specified in 'refindex' not found in data columns.")

        # Use .loc for filtering and .copy()
        data_ref = data.loc[data[varname].isin(varvalue)].copy()
    else:
        data_ref = data.copy() # Use .copy() for default case too

    if data_ref.empty:
         raise ValueError("Filtering with 'refindex' resulted in an empty dataset for reference DMUs.")

    # Store reference DMU indices (original index labels)
    reference_data_index = data_ref.index.tolist()


    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].strip().split(':')[0].strip()
    unoutput_part = parts[1].strip().split(':')[1].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')
    unoutputvars = unoutput_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars + unoutputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")

    # 4. Extract data into numpy arrays
    # Use .values to get underlying numpy array from pandas Series/DataFrame column
    try:
        x = np.column_stack([data_base[selected].values for selected in inputvars])
        y = np.column_stack([data_base[selected].values for selected in outputvars])
        b = np.column_stack([data_base[selected].values for selected in unoutputvars])
        xref = np.column_stack([data_ref[selected].values for selected in inputvars])
        yref = np.column_stack([data_ref[selected].values for selected in outputvars])
        bref = np.column_stack([data_ref[selected].values for selected in unoutputvars])
    except KeyError as e:
         # This should ideally be caught by the check above, but as a safeguard
         raise ValueError(f"Error extracting data for variables: {e}")
    except Exception as e:
         # Catch other potential errors during numpy array creation
         raise ValueError(f"An error occurred during data extraction: {e}")


    # 5. Process gy, gx and perform validation checks (replicating assert_DEA1 logic)
    # Apply list transformations as in assert_DEA1 before checks
    # Ensure tools module and these functions are available
    try:
        y_list = to_2d_list(trans_list(y))
        x_list = to_2d_list(trans_list(x))
        b_list = to_2d_list(trans_list(b))
        yref_list = to_2d_list(trans_list(yref))
        xref_list = to_2d_list(trans_list(xref))
        bref_list = to_2d_list(trans_list(bref))
        gy_list = to_1d_list(gy)
        gx_list = to_1d_list(gx)
        gb_list = to_1d_list(gb)

    except NameError:
        raise NameError("Helper functions (trans_list, to_2d_list, to_1d_list) from tools module are required but not found.")
    except Exception as e:
        raise RuntimeError(f"Error during data list transformation: {e}")


    # Now perform the checks using the list representations (as in original assert_DEA1)
    y_shape = np.asarray(y_list).shape # Use np.asarray to get shape like assert_DEA1
    x_shape = np.asarray(x_list).shape
    b_shape = np.asarray(b_list).shape
    yref_shape = np.asarray(yref_list).shape
    xref_shape = np.asarray(xref_list).shape
    bref_shape = np.asarray(bref_list).shape

    # Check number of DMUs match for evaluated set
    if y_shape[0] != x_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and inputs ({x_shape[0]}).")
    if y_shape[0] != b_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and unoutputs ({b_shape[0]}).")

    # Check number of DMUs match for reference set
    if yref_shape[0] != xref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and inputs ({xref_shape[0]}).")
    if yref_shape[0] != bref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and unoutputs ({bref_shape[0]}).")

    # Check number of variables match between evaluated and reference sets
    if yref_shape[1] != y_shape[1]:
        raise ValueError(f"Number of outputs differs between evaluated ({y_shape[1]}) and reference ({yref_shape[1]}) sets.")
    if xref_shape[1] != x_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({x_shape[1]}) and reference ({xref_shape[1]}) sets.")
    if bref_shape[1] != b_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({b_shape[1]}) and reference ({bref_shape[1]}) sets.")

    # Optional: Check if gx/gy lengths match variable counts if orientation is active
    # Note: Original assert_DEA1 didn't strictly enforce this, but it's good practice.
    # The code in the first DEA class *assumes* gx[j] and gy[k] exist.
    # Let's add these checks.
    if sum(gx_list) >= 1 and len(gx_list) != x.shape[1]:
         raise ValueError(f"Length of gx ({len(gx_list)}) must match the number of inputs ({x.shape[1]}) when input orientation is used.")
    if sum(gy_list) >= 1 and len(gy_list) != y.shape[1]:
         raise ValueError(f"Length of gy ({len(gy_list)}) must match the number of outputs ({y.shape[1]}) when output orientation is used.")
    if sum(gb_list) >= 1 and len(gb_list) != b.shape[1]:
         raise ValueError(f"Length of gb ({len(gb_list)}) must match the number of outputs ({b.shape[1]}) when unoutput orientation is used.")


    # 6. Return processed numpy arrays and the original index lists
    # We return the numpy arrays (y, x, yref, xref) as they are suitable for numerical
    # processing in Pyomo, and the shapes have been validated against the list shapes.
    # We return the processed lists for gy and gx.
    return y, x,b, yref, xref,bref, gy_list, gx_list,gb_list, evaluated_data_index, reference_data_index


def assert_valid_reference_data1(y, x, yref, xref):
    yref = trans_list(yref)
    xref = trans_list(xref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")
    return yref, xref

def assert_DEAweakref(y, x, b, yref, xref, bref):
    yref, xref = assert_valid_reference_data(y, x, yref, xref)

    if type(b) == type(None):
        return yref, xref, None

    bref = to_2d_list(bref)
    bref_shape = np.asarray(bref).shape

    if bref_shape[0] != np.asarray(yref).shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in yref and bref.")
    if bref_shape[1] != np.asarray(b).shape[1]:
        raise ValueError(
            "Number of undesirable outputs must be the same in b and bref.")

    return yref, xref, bref

def assert_DDFref(y, x, yref, xref):
    yref, xref = assert_valid_reference_data(y, x, yref, xref)
    return yref, xref

def assert_DDFweakref(y, x, b, yref, xref, bref):
    yref, xref = assert_valid_reference_data(y, x, yref, xref)

    if type(b) == type(None):
        return yref, xref, None

    bref = to_2d_list(bref)
    bref_shape = np.asarray(bref).shape

    if bref_shape[0] != np.asarray(yref).shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in yref and bref.")
    if bref_shape[1] != np.asarray(b).shape[1]:
        raise ValueError(
            "Number of undesirable outputs must be the same in b and bref.")

    return yref, xref, bref

def assert_CNLSSD(data, sent, z, gy=[1], gx=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')

    # try:
    #     unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    # except:
    #     outputvars = sent.split('=')[1].strip(' ').split(' ')
    #     unoutputvars = None
    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    # if unoutputvars != None:
    #     b = np.column_stack(
    #         [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])
    # print(z)
    y, x, z, gy, gx, basexy = assert_CNLSSD1(y, x, z, gy, gx)


    return y, x, z, gy, gx, basexy

def assert_CNLSSD1(y, x, z=None, gy=[1], gx=[1]):

    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)
    # print(x,"#############")

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    # print(gx,"#############")
    if sum(gx)>=1 and sum(gy)>=1:
        raise ValueError(
            "gy and gx can not be bigger than 1 together.")

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    basexy = []
    if sum(gx) >= 1:
        basexy = [sublist[i] for sublist in x for i in range(len(gx)) if gx[i] == 1]

    elif sum(gy) >= 1:
        basexy = [sublist[i] for sublist in y for i in range(len(gy)) if gy[i] == 1]

    # print(basexy,"xxxxxxxx")
    x = [
        [
            sublist[i] / sublist[i] if gx[i] == 1 else sublist[i]  # 根据 gx 的值决定是否进行除法
            for i in range(len(sublist))
        ]
        for sublist in x
    ]

    y = [
        [
            sublist[i] / sublist[i] if gy[i] == 1 else sublist[i]  # 根据 gy 的值决定是否进行除法
            for i in range(len(sublist))
        ]
        for sublist in y
    ]
    # print(x,"#############")

    # if sum(gx) >= 1:
    #     gx = [1 for _ in gx]
    # elif sum(gy) >= 1:
    #     gy = [1 for _ in gy]
    # print(gx,"#############")

    return y, x, z, gy, gx, basexy

def assert_CNLSSDFweak(data, sent, z, gy=[1], gx=[0], gb=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    if unoutputvars != None:
        b = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])
    # print(z)
    y, x, b, z, gy, gx, gb, basexy = assert_CNLSSDFweak1(y, x, b, z, gy, gx, gb)
    return y, x, b, z, gy, gx, gb, basexy


def assert_CNLSSDFweak1(y, x, b, z=None, gy=[1], gx=[1], gb=[1]):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)

    # print(x,"#############")

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)
    # print(gx,"#############")
    if (sum(gx)>=1 and sum(gy)>=1) or (sum(gx)>=1 and sum(gb)>=1) or (sum(gy)>=1 and sum(gb)>=1):
        raise ValueError(
            "gy, gx and gb can not be bigger than 1 together.")

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if y_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in b and y.")

    if x_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in b and x.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")
    if b_shape[1] != len(gb):
        raise ValueError("Number of inputs must be the same in b and gb.")
    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    basexyb = []
    if sum(gx) >= 1:
        basexyb = [sublist[i] for sublist in x for i in range(len(gx)) if gx[i] == 1]

    elif sum(gy) >= 1:
        basexyb = [sublist[i] for sublist in y for i in range(len(gy)) if gy[i] == 1]

    elif sum(gb) >= 1:
        basexyb = [sublist[i] for sublist in b for i in range(len(gb)) if gb[i] == 1]
    # print(basexyb,"xxxxxxxx")
    x = [
        [
            sublist[i] / sublist[i] if gx[i] == 1 else sublist[i]  # 根据 gx 的值决定是否进行除法
            for i in range(len(sublist))
        ]
        for sublist in x
    ]

    y = [
        [
            sublist[i] / sublist[i] if gy[i] == 1 else sublist[i]  # 根据 gy 的值决定是否进行除法
            for i in range(len(sublist))
        ]
        for sublist in y
    ]
    b = [
        [
            sublist[i] / sublist[i] if gb[i] == 1 else sublist[i]  # 根据 gb 的值决定是否进行除法
            for i in range(len(sublist))
        ]
        for sublist in b
    ]
    # print(x,"#############")
    # print(y,"#############")
    # print(b,"#############")

    # if sum(gx) >= 1:
    #     gx = [1 for _ in gx]
    # elif sum(gy) >= 1:
    #     gy = [1 for _ in gy]
    # print(gx,"#############")

    return y, x, b, z, gy, gx, gb, basexyb

def assert_CNLSSDFweakmeta(data, sent, z, gy=[1], gx=[0], gb=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    if unoutputvars != None:
        b = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])
    # print(z)
    y, x, b, z, gy, gx, gb, basexy = assert_CNLSSDFweak1(y, x, b, z, gy, gx, gb)
    return y, x, b, z, gy, gx, gb, basexy






def assert_DDF(data, sent, gy, gx,evalindex, refindex):
    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        print(evalindex)
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        data_base= data.loc[data[varname1].isin(varvalue1)]
    else:
        data_base= data
    data_index = data_base.index

    if type(refindex) != type(None):
        varname = refindex.split('=')[0]
        varvalue = ast.literal_eval(refindex.split('=')[1])

        data_ref = data.loc[data[varname].isin(varvalue)]
    else:
        data_ref = data

    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')

    x = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in outputvars])
    xref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in inputvars])
    yref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in outputvars])

    y, x, yref, xref, gy, gx = assert_DDF1(y, x, yref, xref, gy, gx)

    return y, x, yref, xref, gy, gx,data_index

def assert_DDF1(y, x, yref, xref, gy, gx):
    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)
    # print(x,"#############")

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    # print(gx,"#############")

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    yref = trans_list(yref)
    xref = trans_list(xref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")

    return y, x, yref, xref, gy, gx




def assert_DDF_with_indices(data, sent, gy, gx, evalindex, refindex):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y"
        gy (list): Output distance vector.
        gx (list): Input distance vector.
        evalindex (str, optional): Filter for evaluated DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).
        refindex (str, optional): Filter for reference DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).

    Returns:
        tuple: (y, x, yref, xref, gy, gx, evaluated_data_index, reference_data_index)
               y, x: numpy arrays for evaluated outputs and inputs.
               yref, xref: numpy arrays for reference outputs and inputs.
               gy, gx: Processed gy and gx lists.
               evaluated_data_index: List of original index labels for evaluated DMUs.
               reference_data_index: List of original index labels for reference DMUs.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """
    assert_unique_index(data)
    # 1. Filter data based on evalindex to get evaluated DMUs
    if evalindex is not None:
        parts = evalindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'evalindex' format. Expected 'varname=value'")
        varname1 = parts[0].strip()
        try:
            varvalue1 = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'evalindex': {parts[1].strip()}")

        # Ensure varvalue1 is iterable for isin
        if not isinstance(varvalue1, (list, tuple, set)):
             varvalue1 = [varvalue1]

        if varname1 not in data.columns:
             raise ValueError(f"Variable '{varname1}' specified in 'evalindex' not found in data columns.")

        # Use .loc for filtering and .copy() to avoid potential SettingWithCopyWarning
        data_base = data.loc[data[varname1].isin(varvalue1)].copy()
    else:
        data_base = data.copy() # Use .copy() for default case too

    if data_base.empty:
         raise ValueError("Filtering with 'evalindex' resulted in an empty dataset for evaluated DMUs.")

    # Store evaluated DMU indices (original index labels)
    evaluated_data_index = data_base.index.tolist()


    # 2. Filter data based on refindex to get reference DMUs
    if refindex is not None:
        parts = refindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'refindex' format. Expected 'varname=value'")
        varname = parts[0].strip()
        try:
            varvalue = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'refindex': {parts[1].strip()}")

        # Ensure varvalue is iterable for isin
        if not isinstance(varvalue, (list, tuple, set)):
             varvalue = [varvalue]

        if varname not in data.columns:
             raise ValueError(f"Variable '{varname}' specified in 'refindex' not found in data columns.")

        # Use .loc for filtering and .copy()
        data_ref = data.loc[data[varname].isin(varvalue)].copy()
    else:
        data_ref = data.copy() # Use .copy() for default case too

    if data_ref.empty:
         raise ValueError("Filtering with 'refindex' resulted in an empty dataset for reference DMUs.")

    # Store reference DMU indices (original index labels)
    reference_data_index = data_ref.index.tolist()


    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].split(':')[0].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")

    # 4. Extract data into numpy arrays
    # Use .values to get underlying numpy array from pandas Series/DataFrame column
    try:
        x = np.column_stack([data_base[selected].values for selected in inputvars])
        y = np.column_stack([data_base[selected].values for selected in outputvars])
        xref = np.column_stack([data_ref[selected].values for selected in inputvars])
        yref = np.column_stack([data_ref[selected].values for selected in outputvars])
    except KeyError as e:
         # This should ideally be caught by the check above, but as a safeguard
         raise ValueError(f"Error extracting data for variables: {e}")
    except Exception as e:
         # Catch other potential errors during numpy array creation
         raise ValueError(f"An error occurred during data extraction: {e}")


    # 5. Process gy, gx and perform validation checks (replicating assert_DEA1 logic)
    # Apply list transformations as in assert_DEA1 before checks
    # Ensure tools module and these functions are available
    try:
        y_list = to_2d_list(trans_list(y))
        x_list = to_2d_list(trans_list(x))
        yref_list = to_2d_list(trans_list(yref))
        xref_list = to_2d_list(trans_list(xref))
        gy_list = to_1d_list(gy)
        gx_list = to_1d_list(gx)
    except NameError:
        raise NameError("Helper functions (trans_list, to_2d_list, to_1d_list) from tools module are required but not found.")
    except Exception as e:
        raise RuntimeError(f"Error during data list transformation: {e}")


    # Now perform the checks using the list representations (as in original assert_DEA1)
    y_shape = np.asarray(y_list).shape # Use np.asarray to get shape like assert_DEA1
    x_shape = np.asarray(x_list).shape
    yref_shape = np.asarray(yref_list).shape
    xref_shape = np.asarray(xref_list).shape


    # Check number of DMUs match for evaluated set
    if y_shape[0] != x_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and inputs ({x_shape[0]}).")

    # Check number of DMUs match for reference set
    if yref_shape[0] != xref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and inputs ({xref_shape[0]}).")

    # Check number of variables match between evaluated and reference sets
    if yref_shape[1] != y_shape[1]:
        raise ValueError(f"Number of outputs differs between evaluated ({y_shape[1]}) and reference ({yref_shape[1]}) sets.")
    if xref_shape[1] != x_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({x_shape[1]}) and reference ({xref_shape[1]}) sets.")

    # Optional: Check if gx/gy lengths match variable counts if orientation is active
    # Note: Original assert_DEA1 didn't strictly enforce this, but it's good practice.
    # The code in the first DEA class *assumes* gx[j] and gy[k] exist.
    # Let's add these checks.
    if sum(gx_list) >= 1 and len(gx_list) != x.shape[1]:
         raise ValueError(f"Length of gx ({len(gx_list)}) must match the number of inputs ({x.shape[1]}) when input orientation is used.")
    if sum(gy_list) >= 1 and len(gy_list) != y.shape[1]:
         raise ValueError(f"Length of gy ({len(gy_list)}) must match the number of outputs ({y.shape[1]}) when output orientation is used.")


    # 6. Return processed numpy arrays and the original index lists
    # We return the numpy arrays (y, x, yref, xref) as they are suitable for numerical
    # processing in Pyomo, and the shapes have been validated against the list shapes.
    # We return the processed lists for gy and gx.
    return y, x, yref, xref, gy_list, gx_list, evaluated_data_index, reference_data_index

# Note: Ensure the 'tools' module is correctly imported and contains
# the functions trans_list, to_2d_list, and to_1d_list with appropriate logic.
# If you don't have these specific functions, you might need to adapt
# the validation logic to work directly with numpy arrays or pandas objects,
# or implement equivalent list transformation functions.











def assert_DDFweak(data,sent, gy, gx, gb,evalindex,refindex):
    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        print(evalindex)
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        data_base= data.loc[data[varname1].isin(varvalue1)]
    else:
        data_base= data

    if type(refindex) != type(None):
        varname = refindex.split('=')[0]
        varvalue = ast.literal_eval(refindex.split('=')[1])

        data_ref = data.loc[data[varname].isin(varvalue)]
    else:
        data_ref = data

    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    x = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in outputvars])
    b = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in unoutputvars])

    xref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in inputvars])
    yref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in outputvars])
    bref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in unoutputvars])

    y, x, b,  gy, gx, gb, yref, xref, bref = assert_DDFweak1(y, x, b, gy, gx, gb, yref, xref, bref)

    return y, x, b,  gy, gx, gb, yref, xref, bref



def assert_DDFweak1(y, x, b, gy, gx, gb, yref, xref, bref):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)
    print(gx,"#############")
    if (sum(gx)>=1 and sum(gy)>=1) or (sum(gx)>=1 and sum(gb)>=1) or (sum(gy)>=1 and sum(gb)>=1):
        raise ValueError(
            "gy, gx and gb can not be bigger than 1 together.")


    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")
    if y_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in b and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if b_shape[1] != len(gb):
        raise ValueError("Number of inputs must be the same in b and gb.")

    yref = trans_list(yref)
    xref = trans_list(xref)
    bref = trans_list(bref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)
    bref = to_2d_list(bref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape
    bref_shape = np.asarray(bref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")

    return y, x, b,gy, gx, gb, yref, xref, bref




def assert_NDDFweak(data,sent, gy, gx, gb,evalindex,refindex):
    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        print(evalindex)
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        data_base= data.loc[data[varname1].isin(varvalue1)]
    else:
        data_base= data

    if type(refindex) != type(None):
        varname = refindex.split('=')[0]
        varvalue = ast.literal_eval(refindex.split('=')[1])

        data_ref = data.loc[data[varname].isin(varvalue)]
    else:
        data_ref = data

    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    x = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in outputvars])
    b = np.column_stack(
        [np.asanyarray(data_base[selected]).T for selected in unoutputvars])

    xref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in inputvars])
    yref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in outputvars])
    bref = np.column_stack(
        [np.asanyarray(data_ref[selected]).T for selected in unoutputvars])

    y, x, b,  gy, gx, gb, yref, xref, bref = assert_NDDFweak1(y, x, b, gy, gx, gb, yref, xref, bref)

    return y, x, b,  gy, gx, gb, yref, xref, bref



def assert_NDDFweak1(y, x, b, gy, gx, gb, yref, xref, bref):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)
    print(gx,"#############")
    if (sum(gx)>=1 and sum(gy)>=1) or (sum(gx)>=1 and sum(gb)>=1) or (sum(gy)>=1 and sum(gb)>=1):
        raise ValueError(
            "gy, gx and gb can not be bigger than 1 together.")


    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")
    if y_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in b and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if b_shape[1] != len(gb):
        raise ValueError("Number of inputs must be the same in b and gb.")

    yref = trans_list(yref)
    xref = trans_list(xref)
    bref = trans_list(bref)

    yref = to_2d_list(yref)
    xref = to_2d_list(xref)
    bref = to_2d_list(bref)

    yref_shape = np.asarray(yref).shape
    xref_shape = np.asarray(xref).shape
    bref_shape = np.asarray(bref).shape

    if yref_shape[0] != xref_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in xref and yref.")
    if yref_shape[1] != np.asarray(y).shape[1]:
        raise ValueError(
            "Number of outputs must be the same in y and yref.")
    if xref_shape[1] != np.asarray(x).shape[1]:
        raise ValueError(
            "Number of inputs must be the same in x and xref.")

    return y, x, b,gy, gx, gb, yref, xref, bref






def _equal_group_weights(gx_list, gy_list, gb_list):
    """Default NDDF weights: the equal-group rule of §6.2.3 / §7.3.

    The total weight 1 is split evenly over the *active* groups (those with
    ``g != 0``) and then evenly over the variables inside each active group;
    variables with ``g = 0`` get weight 0.  Under the standard direction
    ``(gx, gy, gb) = (0, 1, 1)`` this yields ``w_Y = w_CO2 = 0.5``, and under
    the comprehensive direction ``(1, 1, 1)`` each of the three groups gets
    ``1/3``.

    Args:
        gx_list, gy_list, gb_list (list): direction vectors.

    Returns:
        list: one weight per variable, ordered as ``sent`` declares them
        (inputs, then desirable outputs, then undesirable outputs); the
        weights sum to one whenever at least one dimension is active.
    """
    groups = [list(gx_list), list(gy_list), list(gb_list)]
    active = [[k for k, g in enumerate(g) if float(g) != 0.0] for g in groups]
    n_active = sum(1 for a in active if a)
    out = []
    if n_active == 0:
        for g in groups:
            out.extend([0.0] * len(g))
        return out
    share = 1.0 / n_active
    for g, pos in zip(groups, active):
        per = share / len(pos) if pos else 0.0
        out.extend([per if k in pos else 0.0 for k in range(len(g))])
    return out



def _resolve_nddf_weights(weight, inputvars, outputvars, unoutputvars,
                          gx_list, gy_list, gb_list):
    """Normalise a user-supplied NDDF weight vector into ``(wx, wy, wb)``.

    The NDDF objective is :math:`\\boldsymbol{w}'\\boldsymbol{\\beta}`.  The
    weight vector is a *parameter* set by the researcher, exactly like the
    direction vector :math:`g`; it is normalised here so that it sums to one
    over the **active** dimensions (those with :math:`g \\neq 0`), which keeps
    the translation property of the directional distance function and lets the
    objective be read as an average proportional improvement.

    Args:
        weight (dict or sequence): either ``{"Y": 0.6, "CO2": 0.4}`` keyed by
            variable name, or a positional sequence ordered as the ``sent``
            string declares them (inputs, then desirable outputs, then
            undesirable outputs).
        inputvars, outputvars, unoutputvars (list of str): variable names.
        gx_list, gy_list, gb_list (list): direction vectors.

    Returns:
        tuple: ``(wx, wy, wb)`` -- normalised weight lists, one per variable,
        with zero weight on every inactive dimension.
    """
    names = list(inputvars) + list(outputvars) + list(unoutputvars)
    gvals = list(gx_list) + list(gy_list) + list(gb_list)
    active = [i for i, g in enumerate(gvals) if float(g) != 0.0]

    if isinstance(weight, dict):
        unknown = [k for k in weight if k not in names]
        if unknown:
            raise ValueError(
                f"Unknown variable(s) in nddf weight: {unknown}. "
                f"Valid names are {names}."
            )
        raw = [float(weight.get(n, 0.0)) for n in names]
    else:
        raw = [float(v) for v in weight]
        if len(raw) != len(names):
            raise ValueError(
                f"Length of nddf weight ({len(raw)}) must match the number of "
                f"variables ({len(names)}): {names}."
            )

    if any(v < 0 for v in raw):
        raise ValueError("nddf weights must be non-negative.")
    inactive_given = [names[i] for i in range(len(names))
                      if i not in active and raw[i] != 0.0]
    if inactive_given:
        raise ValueError(
            f"nddf weight given to variable(s) {inactive_given} whose direction "
            "g is 0: no beta is defined there, so the weight has no effect. "
            "Drop them from the direction or set their weight to 0."
        )

    total = sum(raw[i] for i in active)
    if total <= 0:
        raise ValueError(
            "The sum of nddf weights over the active (g != 0) variables must be "
            "strictly positive."
        )
    raw = [v / total for v in raw]

    n_in, n_out = len(inputvars), len(outputvars)
    return raw[:n_in], raw[n_in:n_in + n_out], raw[n_in + n_out:]


def assert_NDDFweak_with_indices(data, sent, gy, gx,gb, evalindex, refindex, weight=None):
    """
    Validates DEA input data and returns processed numpy arrays and original indices.

    Args:
        data (pandas.DataFrame): The input data containing all variables and DMUs.
        sent (str): String specifying input and output variables. e.g., "K L = Y:CO2"
        gy (list): Output distance vector.
        gx (list): Input distance vector.
        gb (list): Input distance vector.
        evalindex (str, optional): Filter for evaluated DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).
        refindex (str, optional): Filter for reference DMUs. e.g., "Year=[2010]". Defaults to None (all DMUs).
        weight (dict or list, optional): NDDF objective weights. ``None``
            (default) uses the equal-group rule: the total weight 1 is split
            evenly across the *active* groups (those with ``g != 0``) and then
            evenly across the variables inside each group.  Otherwise pass a
            dict keyed by variable name (``{"Y": 0.6, "CO2": 0.4}``) or a
            positional sequence ordered as ``sent`` declares the variables; the
            weights are renormalised to sum to one over the active dimensions
            (see :func:`_resolve_nddf_weights`).

    Returns:
        tuple: (y, x, yref, xref, gy, gx, evaluated_data_index, reference_data_index)
               y, x: numpy arrays for evaluated outputs and inputs.
               yref, xref: numpy arrays for reference outputs and inputs.
               gy, gx: Processed gy and gx lists.
               evaluated_data_index: List of original index labels for evaluated DMUs.
               reference_data_index: List of original index labels for reference DMUs.
               wx, wy, wb: weight vectors used in the NDDF objective.

    Raises:
        ValueError: If data format or dimensions are inconsistent.
    """
    assert_unique_index(data)
    # 1. Filter data based on evalindex to get evaluated DMUs
    if evalindex is not None:
        parts = evalindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'evalindex' format. Expected 'varname=value'")
        varname1 = parts[0].strip()
        try:
            varvalue1 = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'evalindex': {parts[1].strip()}")

        # Ensure varvalue1 is iterable for isin
        if not isinstance(varvalue1, (list, tuple, set)):
             varvalue1 = [varvalue1]

        if varname1 not in data.columns:
             raise ValueError(f"Variable '{varname1}' specified in 'evalindex' not found in data columns.")

        # Use .loc for filtering and .copy() to avoid potential SettingWithCopyWarning
        data_base = data.loc[data[varname1].isin(varvalue1)].copy()
    else:
        data_base = data.copy() # Use .copy() for default case too

    if data_base.empty:
         raise ValueError("Filtering with 'evalindex' resulted in an empty dataset for evaluated DMUs.")

    # Store evaluated DMU indices (original index labels)
    evaluated_data_index = data_base.index.tolist()


    # 2. Filter data based on refindex to get reference DMUs
    if refindex is not None:
        parts = refindex.split('=')
        if len(parts) != 2:
            raise ValueError("Invalid 'refindex' format. Expected 'varname=value'")
        varname = parts[0].strip()
        try:
            varvalue = ast.literal_eval(parts[1].strip())
        except (ValueError, SyntaxError):
             raise ValueError(f"Invalid value format in 'refindex': {parts[1].strip()}")

        # Ensure varvalue is iterable for isin
        if not isinstance(varvalue, (list, tuple, set)):
             varvalue = [varvalue]

        if varname not in data.columns:
             raise ValueError(f"Variable '{varname}' specified in 'refindex' not found in data columns.")

        # Use .loc for filtering and .copy()
        data_ref = data.loc[data[varname].isin(varvalue)].copy()
    else:
        data_ref = data.copy() # Use .copy() for default case too

    if data_ref.empty:
         raise ValueError("Filtering with 'refindex' resulted in an empty dataset for reference DMUs.")

    # Store reference DMU indices (original index labels)
    reference_data_index = data_ref.index.tolist()


    # 3. Parse sent string to identify input and output variables
    parts = sent.split('=')
    if len(parts) != 2:
        raise ValueError("Invalid 'sent' format. Expected 'inputs = outputs[:unwanted_outputs]'")

    input_part = parts[0].strip()
    # Split output part by ':', take the first part (outputs)
    output_part = parts[1].strip().split(':')[0].strip()
    unoutput_part = parts[1].strip().split(':')[1].strip()

    inputvars = input_part.split(' ')
    outputvars = output_part.split(' ')
    unoutputvars = unoutput_part.split(' ')

    # Basic check if specified variables exist in the original data columns
    all_vars = inputvars + outputvars + unoutputvars
    missing_vars = [v for v in all_vars if v not in data.columns]
    if missing_vars:
        raise ValueError(f"Specified variables not found in data columns: {missing_vars}")

    # 4. Extract data into numpy arrays
    # Use .values to get underlying numpy array from pandas Series/DataFrame column
    try:
        x = np.column_stack([data_base[selected].values for selected in inputvars])
        y = np.column_stack([data_base[selected].values for selected in outputvars])
        b = np.column_stack([data_base[selected].values for selected in unoutputvars])
        xref = np.column_stack([data_ref[selected].values for selected in inputvars])
        yref = np.column_stack([data_ref[selected].values for selected in outputvars])
        bref = np.column_stack([data_ref[selected].values for selected in unoutputvars])
    except KeyError as e:
         # This should ideally be caught by the check above, but as a safeguard
         raise ValueError(f"Error extracting data for variables: {e}")
    except Exception as e:
         # Catch other potential errors during numpy array creation
         raise ValueError(f"An error occurred during data extraction: {e}")


    # 5. Process gy, gx and perform validation checks (replicating assert_DEA1 logic)
    # Apply list transformations as in assert_DEA1 before checks
    # Ensure tools module and these functions are available
    try:
        y_list = to_2d_list(trans_list(y))
        x_list = to_2d_list(trans_list(x))
        b_list = to_2d_list(trans_list(b))
        yref_list = to_2d_list(trans_list(yref))
        xref_list = to_2d_list(trans_list(xref))
        bref_list = to_2d_list(trans_list(bref))
        gy_list = to_1d_list(gy)
        gx_list = to_1d_list(gx)
        gb_list = to_1d_list(gb)

    except NameError:
        raise NameError("Helper functions (trans_list, to_2d_list, to_1d_list) from tools module are required but not found.")
    except Exception as e:
        raise RuntimeError(f"Error during data list transformation: {e}")


    # Now perform the checks using the list representations (as in original assert_DEA1)
    y_shape = np.asarray(y_list).shape # Use np.asarray to get shape like assert_DEA1
    x_shape = np.asarray(x_list).shape
    b_shape = np.asarray(b_list).shape
    yref_shape = np.asarray(yref_list).shape
    xref_shape = np.asarray(xref_list).shape
    bref_shape = np.asarray(bref_list).shape

    # Check number of DMUs match for evaluated set
    if y_shape[0] != x_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and inputs ({x_shape[0]}).")
    if y_shape[0] != b_shape[0]:
        raise ValueError(f"Number of evaluated DMUs differs between outputs ({y_shape[0]}) and unoutputs ({b_shape[0]}).")

    # Check number of DMUs match for reference set
    if yref_shape[0] != xref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and inputs ({xref_shape[0]}).")
    if yref_shape[0] != bref_shape[0]:
        raise ValueError(f"Number of reference DMUs differs between outputs ({yref_shape[0]}) and unoutputs ({bref_shape[0]}).")

    # Check number of variables match between evaluated and reference sets
    if yref_shape[1] != y_shape[1]:
        raise ValueError(f"Number of outputs differs between evaluated ({y_shape[1]}) and reference ({yref_shape[1]}) sets.")
    if xref_shape[1] != x_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({x_shape[1]}) and reference ({xref_shape[1]}) sets.")
    if bref_shape[1] != b_shape[1]:
        raise ValueError(f"Number of inputs differs between evaluated ({b_shape[1]}) and reference ({bref_shape[1]}) sets.")

    # Optional: Check if gx/gy lengths match variable counts if orientation is active
    # Note: Original assert_DEA1 didn't strictly enforce this, but it's good practice.
    # The code in the first DEA class *assumes* gx[j] and gy[k] exist.
    # Let's add these checks.
    if sum(gx_list) >= 1 and len(gx_list) != x.shape[1]:
         raise ValueError(f"Length of gx ({len(gx_list)}) must match the number of inputs ({x.shape[1]}) when input orientation is used.")
    if sum(gy_list) >= 1 and len(gy_list) != y.shape[1]:
         raise ValueError(f"Length of gy ({len(gy_list)}) must match the number of outputs ({y.shape[1]}) when output orientation is used.")
    if sum(gb_list) >= 1 and len(gb_list) != b.shape[1]:
         raise ValueError(f"Length of gb ({len(gb_list)}) must match the number of outputs ({b.shape[1]}) when unoutput orientation is used.")


    # 6. Weight vector 'w' of the NDDF objective w'beta
    num_inputs = len(inputvars)
    num_good_outputs = len(outputvars)
    num_bad_outputs = len(unoutputvars)

    if weight is None:
        # Default (equal-group) rule: the total weight 1 is split evenly over
        # the active groups (those with g != 0) and then evenly over the
        # variables inside each group.
        w = _equal_group_weights(gx_list, gy_list, gb_list)
        wx = w[:num_inputs]
        wy = w[num_inputs : num_inputs + num_good_outputs]
        wb = w[num_inputs + num_good_outputs :]
    else:
        # User-supplied weights: an exogenous parameter of the NDDF objective,
        # exactly like the direction vector g.  Normalised to sum to one over
        # the active dimensions.
        wx, wy, wb = _resolve_nddf_weights(
            weight, inputvars, outputvars, unoutputvars, gx_list, gy_list, gb_list
        )


    # 7. Return processed numpy arrays and the original index lists
    # We return the numpy arrays (y, x, yref, xref) as they are suitable for numerical
    # processing in Pyomo, and the shapes have been validated against the list shapes.
    # We return the processed lists for gy and gx.
    return y, x,b, outputvars,inputvars,unoutputvars,yref, xref,bref, gy_list, gx_list,gb_list,wx,wy,wb, evaluated_data_index, reference_data_index


def assert_optimized(optimization_status):
    if optimization_status == 0:
        raise Exception(
            "Model isn't optimized. Use optimize() method to estimate the model.")


def assert_contextual_variable(z):
    if type(z) == type(None):
        raise Exception(
            "Estimated coefficient (lamda) cannot be retrieved due to no contextual variable (z variable) included in the model.")

def assert_desirable_output(y):
    if type(y) == type(None):
        raise Exception(
            "Estimated coefficient (gamma) cannot be retrieved due to no desirable output (y variable) included in the model.")

def assert_undesirable_output(b):
    if type(b) == type(None):
        raise Exception(
            "Estimated coefficient (delta) cannot be retrieved due to no undesirable output (b variable) included in the model.")


def assert_various_return_to_scale(rts):
    if rts == RTS_CRS:
        raise Exception(
            "Estimated intercept (alpha) cannot be retrieved due to the constant returns-to-scale assumption.")


def assert_various_return_to_scale_alpha(rts):
    if rts == RTS_CRS:
        raise Exception(
            "Omega cannot be retrieved due to the constant returns-to-scale assumption.")


def assert_solver_available_locally(solver):
    if not SolverFactory(solver).available():
        raise ValueError("Solver {} is not available locally.".format(solver))


def assert_CNLSDDF(data, sent, z, gy=[1], gx=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')

    # try:
    #     unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    # except:
    #     outputvars = sent.split('=')[1].strip(' ').split(' ')
    #     unoutputvars = None
    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    # if unoutputvars != None:
    #     b = np.column_stack(
    #         [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])

    y, x, z, gy, gx, basexy = assert_CNLSDDF1(y, x, z, gy, gx)
    return y, x, z, gy, gx, basexy

def assert_CNLSDDF1(y, x, z=None, gy=[1], gx=[1]):
    """Validate and translate DDF data with a unified anchor rule.

    The ordinary DDF uses the same anchor convention as CNLSDDFweak:
    choose the first positive gy as the scalar output anchor; if no gy is
    active, choose the first positive gx as the input anchor.  The translated
    data satisfy y' = y - base * gy and x' = x + base * gx.  This supports
    joint gy+gx directions and positive direction values other than exactly 1.
    """
    y = to_2d_list(trans_list(y))
    x = to_2d_list(trans_list(x))
    gy = to_1d_list(gy)
    gx = to_1d_list(gx)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError("Number of DMUs must be the same in x and y.")
    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")
    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if type(z) != type(None):
        z = to_2d_list(trans_list(z))
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError("Number of DMUs must be the same in y and z.")

    if any(v > 0 for v in gy):
        index = next(i for i, v in enumerate(gy) if v > 0)
        basexy = [row[index] / gy[index] for row in y]
    elif any(v > 0 for v in gx):
        index = next(i for i, v in enumerate(gx) if v > 0)
        basexy = [-row[index] / gx[index] for row in x]
    else:
        raise ValueError("At least one element of gy or gx must be positive.")

    y = [[elem - basexy[i] * gy[j] for j, elem in enumerate(row)] for i, row in enumerate(y)]
    x = [[elem + basexy[i] * gx[j] for j, elem in enumerate(row)] for i, row in enumerate(x)]

    return y, x, z, gy, gx, basexy


def assert_CNLSDDFweak(data, sent, z, gy=[1], gx=[0], gb=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None
    # print(zvars,"ssssssssssss")
    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    if unoutputvars != None:
        b = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])
    # print(z)
    y, x, b, z, gy, gx, gb, basexy = assert_CNLSDDFweak1(y, x, b, z, gy, gx, gb)
    return y, x, b, z, gy, gx, gb, basexy

def assert_CNLSDDFweak1(y, x, b, z=None, gy=[1], gx=[1], gb=[1]):
    """Validate and translate weak-disposability DDF data.

    The directional distance transformation chooses one active direction as the
    scalar translation anchor and shifts all variables by the same DDF scalar:
    y' = y - base * gy, x' = x + base * gx, b' = b + base * gb.
    For output directions base is positive; for input / bad-output directions
    base is negative. This supports joint directions such as gx+gy+gb.
    """
    y = to_2d_list(trans_list(y))
    x = to_2d_list(trans_list(x))
    b = to_2d_list(trans_list(b))
    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError("Number of DMUs must be the same in x and y.")
    if y_shape[0] != b_shape[0]:
        raise ValueError("Number of DMUs must be the same in b and y.")
    if x_shape[0] != b_shape[0]:
        raise ValueError("Number of DMUs must be the same in x and b.")
    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")
    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")
    if b_shape[1] != len(gb):
        raise ValueError("Number of undesirable outputs must be the same in b and gb.")

    if type(z) != type(None):
        z = to_2d_list(trans_list(z))
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError("Number of DMUs must be the same in y and z.")

    if any(v > 0 for v in gy):
        index = next(i for i, v in enumerate(gy) if v > 0)
        basexyb = [row[index] / gy[index] for row in y]
    elif any(v > 0 for v in gx):
        index = next(i for i, v in enumerate(gx) if v > 0)
        basexyb = [-row[index] / gx[index] for row in x]
    elif any(v > 0 for v in gb):
        index = next(i for i, v in enumerate(gb) if v > 0)
        basexyb = [-row[index] / gb[index] for row in b]
    else:
        raise ValueError("At least one element of gy, gx, or gb must be positive.")

    y = [[elem - basexyb[i] * gy[j] for j, elem in enumerate(row)] for i, row in enumerate(y)]
    x = [[elem + basexyb[i] * gx[j] for j, elem in enumerate(row)] for i, row in enumerate(x)]
    b = [[elem + basexyb[i] * gb[j] for j, elem in enumerate(row)] for i, row in enumerate(b)]

    return y, x, b, z, gy, gx, gb, basexyb


def assert_CNLSDDFweakmeta(data, sent, z, gddf, gy=[1], gx=[0], gb=[0]):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')

    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    x = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in inputvars])
    y = np.column_stack(
        [np.asanyarray(data[selected]).T for selected in outputvars])
    if unoutputvars != None:
        b = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in unoutputvars])
    if zvars != None:
        z = np.column_stack(
            [np.asanyarray(data[selected]).T for selected in zvars])
    # print(z)
    y, x, b, z, gy, gx, gb, basexy, basexy_old = assert_CNLSDDFweakmeta1(y, x, b, z, gddf, gy, gx, gb)
    return y, x, b, z, gy, gx, gb, basexy, basexy_old

def assert_CNLSDDFweakmeta1(y, x, b, z, gddf, gy=[1], gx=[1], gb=[1]):
    """Validate and translate weak-disposability meta-frontier DDF data.

    The first-stage group inefficiency gddf is removed along the same direction
    before fitting the meta-frontier: y^g=y+gddf*gy, x^g=x-gddf*gx,
    b^g=b-gddf*gb. The translated base is then computed from the adjusted
    point. basexyb_old keeps the observed-data anchor; basexyb is the adjusted
    meta-frontier anchor.
    """
    y = to_2d_list(trans_list(y))
    x = to_2d_list(trans_list(x))
    b = to_2d_list(trans_list(b))
    gy = to_1d_list(gy)
    gx = to_1d_list(gx)
    gb = to_1d_list(gb)
    gddf = np.asarray(gddf, dtype=float).reshape(-1).tolist()

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError("Number of DMUs must be the same in x and y.")
    if y_shape[0] != b_shape[0]:
        raise ValueError("Number of DMUs must be the same in b and y.")
    if x_shape[0] != b_shape[0]:
        raise ValueError("Number of DMUs must be the same in x and b.")
    if y_shape[0] != len(gddf):
        raise ValueError("Number of DMUs must be the same in y and gddf.")
    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")
    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")
    if b_shape[1] != len(gb):
        raise ValueError("Number of undesirable outputs must be the same in b and gb.")

    if type(z) != type(None):
        z = to_2d_list(trans_list(z))
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError("Number of DMUs must be the same in y and z.")

    y_old = [row[:] for row in y]
    x_old = [row[:] for row in x]
    b_old = [row[:] for row in b]

    y = [[elem + gddf[i] * gy[j] for j, elem in enumerate(row)] for i, row in enumerate(y)]
    x = [[elem - gddf[i] * gx[j] for j, elem in enumerate(row)] for i, row in enumerate(x)]
    b = [[elem - gddf[i] * gb[j] for j, elem in enumerate(row)] for i, row in enumerate(b)]

    if any(v > 0 for v in gy):
        index = next(i for i, v in enumerate(gy) if v > 0)
        basexyb_old = [row[index] / gy[index] for row in y_old]
        basexyb = [row[index] / gy[index] for row in y]
    elif any(v > 0 for v in gx):
        index = next(i for i, v in enumerate(gx) if v > 0)
        basexyb_old = [-row[index] / gx[index] for row in x_old]
        basexyb = [-row[index] / gx[index] for row in x]
    elif any(v > 0 for v in gb):
        index = next(i for i, v in enumerate(gb) if v > 0)
        basexyb_old = [-row[index] / gb[index] for row in b_old]
        basexyb = [-row[index] / gb[index] for row in b]
    else:
        raise ValueError("At least one element of gy, gx, or gb must be positive.")

    y = [[elem - basexyb[i] * gy[j] for j, elem in enumerate(row)] for i, row in enumerate(y)]
    x = [[elem + basexyb[i] * gx[j] for j, elem in enumerate(row)] for i, row in enumerate(x)]
    b = [[elem + basexyb[i] * gb[j] for j, elem in enumerate(row)] for i, row in enumerate(b)]

    return y, x, b, z, gy, gx, gb, basexyb, basexyb_old


def assert_valid_direciontal_data_with_z(y, x, b=None,z=None, gy=[1], gx=[1], gb=None):
    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)

    gy = to_1d_list(gy)
    gx = to_1d_list(gx)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if y_shape[1] != len(gy):
        raise ValueError("Number of outputs must be the same in y and gy.")

    if x_shape[1] != len(gx):
        raise ValueError("Number of inputs must be the same in x and gx.")

    if type(b) != type(None):
        b = trans_list(b)
        b = to_2d_list(b)
        gb = to_1d_list(gb)
        b_shape = np.asarray(b).shape
        if b_shape[0] != b_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and b.")
        if b_shape[1] != len(gb):
            raise ValueError(
                "Number of undesirable outputs must be the same in b and gb.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")
    return y, x, b,z, gy, gx, gb

def assert_valid_wp_data_x(y, x, b, z=None):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)
    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if len(y_shape) == 2 and y_shape[1] != 1:
        raise ValueError(
            "The multidimensional output data is supported by direciontal based models.")

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if x_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and b.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    return y, x, b, z

def assert_valid_wp_data_b(y, x, b, z=None):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_2d_list(y)
    x = to_2d_list(x)
    b = to_1d_list(b)
    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if len(y_shape) == 2 and y_shape[1] != 1:
        raise ValueError(
            "The multidimensional output data is supported by direciontal based models.")

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if x_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and b.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    return y, x, b, z

def assert_valid_wp_data(y, x, b, z=None):
    y = trans_list(y)
    x = trans_list(x)
    b = trans_list(b)

    y = to_1d_list(y)
    x = to_2d_list(x)
    b = to_2d_list(b)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape
    b_shape = np.asarray(b).shape

    if len(y_shape) == 2 and y_shape[1] != 1:
        raise ValueError(
            "The multidimensional output data is supported by direciontal based models.")

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if x_shape[0] != b_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and b.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    return y, x, b, z


def assert_valid_mupltiple_x_y_data(y, x, z=None):
    y = trans_list(y)
    x = trans_list(x)

    y = to_2d_list(y)
    x = to_2d_list(x)

    y_shape = np.asarray(y).shape
    x_shape = np.asarray(x).shape

    if y_shape[0] != x_shape[0]:
        raise ValueError(
            "Number of DMUs must be the same in x and y.")

    if type(z) != type(None):
        z = trans_list(z)
        z = to_2d_list(z)
        z_shape = np.asarray(z).shape
        if y_shape[0] != z_shape[0]:
            raise ValueError(
                "Number of DMUs must be the same in y and z.")

    return y, x, z

def assert_valid_yxbz_nog(sent,z):
    inputvars = sent.split('=')[0].strip(' ').split(' ')

    try:
        outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
        unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    except:
        outputvars = sent.split('=')[1].strip(' ').split(' ')
        unoutputvars = None
    zvars=z.strip(' ').split(' ') if type(z)!=type(None) else None

    return outputvars,inputvars,unoutputvars,zvars

def assert_valid_yxb(sent,gy,gx,gb):
    inputvars = sent.split('=')[0].strip(' ').split(' ')

    try:
        outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
        unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    except:
        outputvars = sent.split('=')[1].strip(' ').split(' ')
        unoutputvars = None

    if len(outputvars) != gy.shape[1]:
        raise ValueError("Number of outputs must be the same in y and gy.")
    if len(inputvars) != gx.shape[1]:
        raise ValueError("Number of inputs must be the same in x and gx.")

    if type(gb) != type(None):
        if len(unoutputvars) != gb.shape[1]:
            raise ValueError(
                "Number of undesirable outputs must be the same in b and gb.")
        gb.columns = unoutputvars
    gy.columns,gx.columns ,=outputvars,inputvars,
    return outputvars,inputvars,unoutputvars,gy,gx,gb

def assert_valid_yxb2(evalindex,refindex,data,outputvars,inputvars,unoutputvars):

    if type(evalindex) != type(None):
        varname1 = evalindex.split('=')[0]
        varvalue1 = ast.literal_eval(evalindex.split('=')[1])
        y, x, b = data.loc[data[varname1].isin(varvalue1), outputvars
        ], data.loc[data[varname1].isin(varvalue1), inputvars
        ], data.loc[data[varname1].isin(varvalue1), unoutputvars
        ]

    else:
        y, x, b = data.loc[:, outputvars], data.loc[:, inputvars], data.loc[:, unoutputvars ]

    if type(refindex) != type(None):
        varname=refindex.split('=')[0]
        varvalue=ast.literal_eval(refindex.split('=')[1])

        yref, xref, bref = data.loc[data[varname].isin(varvalue), outputvars
                                            ], data.loc[data[varname].isin(varvalue), inputvars
                                            ], data.loc[data[varname].isin(varvalue), unoutputvars
                                            ]
    else:
        yref, xref, bref = data.loc[:, outputvars], data.loc[:, inputvars], data.loc[:, unoutputvars ]
    return y,x,b,yref,xref,bref




def assert_valid_yxbz2(evalindex,refindex,data,outputvars,inputvars,unoutputvars,zvars):


    if type(evalindex) != type(None):
        varname = evalindex.split('=')[0]
        yr = ast.literal_eval(evalindex.split('=')[1])
        y, x, b,z = data.loc[data[varname].isin(yr), outputvars], \
                    data.loc[data[varname].isin(yr), inputvars], \
                    data.loc[data[varname].isin(yr), unoutputvars], \
                    data.loc[data[varname].isin(yr), zvars] if type(zvars) != type(None) else None
        if type(refindex) != type(None):
            yrref = ast.literal_eval(refindex.split('=')[1])

            if len(set(yr) - set(yrref)) > 0:
                print("ssssssssssssss1111111")
                raise ValueError(
                    "You must specify basic data smaller than reference data.")
            else:
                print("ssssssssssssss22222222")
                yrref2 = list(set(yrref) - set(yr))
                try:
                    print(yrref2[0])
                    yref, xref, bref, zref = data.loc[data[varname].isin(yrref2), outputvars], \
                        data.loc[data[varname].isin(yrref2), inputvars], \
                        data.loc[data[varname].isin(yrref2), unoutputvars], \
                        data.loc[data[varname].isin(yrref2), zvars] if type(zvars) != type(None) else None
                except:
                    yref, xref, bref, zref = None, \
                        None, \
                        None, \
                        None
        elif type(refindex) == type(None):
            yrref = list(data[varname].unique())
            if len(set(yr) - set(yrref)) > 0:
                print("ssssssssssssss1111111")
                raise ValueError(
                    "You must specify basic data smaller than reference data.")
            else:

                print("ssssssssssssss22222222")
                yrref2 = list(set(yrref) - set(yr))
                try:
                    print(yrref2[0])
                    yref, xref, bref, zref = data.loc[data[varname].isin(yrref2), outputvars], \
                        data.loc[data[varname].isin(yrref2), inputvars], \
                        data.loc[data[varname].isin(yrref2), unoutputvars], \
                        data.loc[data[varname].isin(yrref2), zvars] if type(zvars) != type(None) else None
                except:
                    yref, xref, bref, zref = None, \
                        None, \
                        None, \
                        None

    else:
        y, x, b,z = data.loc[:, outputvars], data.loc[:, inputvars], data.loc[:, unoutputvars],\
                    data.loc[:, zvars] if type(zvars) != type(None) else None

        if type(refindex) != type(None):
            varname = refindex.split('=')[0]
            yrref = ast.literal_eval(refindex.split('=')[1])
            yr = list(data[varname].unique())
            if len(set(yr) - set(yrref)) > 0:
                print("ssssssssssssss1111111")
                raise ValueError(
                    "You must specify basic data smaller than reference data.")
            else:
                print("ssssssssssssss22222222")
                yrref2 = list(set(yrref) - set(yr))
                try:
                    print(yrref2[0])
                    yref, xref, bref, zref = data.loc[data[varname].isin(yrref2), outputvars], \
                        data.loc[data[varname].isin(yrref2), inputvars], \
                        data.loc[data[varname].isin(yrref2), unoutputvars], \
                        data.loc[data[varname].isin(yrref2), zvars] if type(zvars) != type(None) else None
                except:
                    yref, xref, bref, zref = None, \
                        None, \
                        None, \
                        None
        elif type(refindex) == type(None):
            yref, xref, bref, zref = None, \
                None, \
                None, \
                None


    if type(yref) != type(None):
        referenceflag = True
    else:
        referenceflag = False

    # print("1",y)
    # print("2",yref)
    # print("3",referenceflag)
    return y,x,b,z,yref,xref,bref,zref,referenceflag

def assert_valid_yxbz(sent,gy,gx,gb,z=None):
    inputvars = sent.split('=')[0].strip(' ').split(' ')

    try:
        outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
        unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    except:
        outputvars = sent.split('=')[1].strip(' ').split(' ')
        unoutputvars = None

    zvars = z.strip(' ').split(' ') if type(z) != type(None) else None

    gy_values = np.asarray(gy, dtype=float).reshape(-1)
    gx_values = np.asarray(gx, dtype=float).reshape(-1)
    if len(outputvars) != len(gy_values):
        raise ValueError("Number of outputs must be the same in y and gy.")
    if len(inputvars) != len(gx_values):
        raise ValueError("Number of inputs must be the same in x and gx.")

    gy = pd.Series(gy_values, index=outputvars, name='gy')
    gx = pd.Series(gx_values, index=inputvars, name='gx')

    if type(gb) != type(None):
        if unoutputvars is None:
            raise ValueError("Undesirable-output directions gb require undesirable outputs in sent.")
        gb_values = np.asarray(gb, dtype=float).reshape(-1)
        if len(unoutputvars) != len(gb_values):
            raise ValueError("Number of undesirable outputs must be the same in b and gb.")
        gb = pd.Series(gb_values, index=unoutputvars, name='gb')

    return outputvars,inputvars,unoutputvars,zvars,gy,gx,gb

def assert_valid_yxb_drf(sent,fenmu,fenzi):
    inputvars = sent.split('=')[0].strip(' ').split(' ')
    outputvars = sent.split('=')[1].split(':')[0].strip(' ').split(' ')
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')
    vars=inputvars +outputvars+unoutputvars
    if fenmu not in vars:
        raise ValueError("fenmu must be in sent.")
    if fenzi not in vars:
        raise ValueError("fenzi must be in sent.")

    varslt = {"inputvars": inputvars,
              "outputvars": outputvars,
              "unoutputvars": unoutputvars,
              }
    obj_coeflt = {"xobj_coef": len(inputvars) * [0],
                  "yobj_coef": len(outputvars) * [0],
                  "bobj_coef": len(unoutputvars) * [0]
                  }

    rule4_coeflt = {"xrule4_coef": len(inputvars) * [0],
                    "yrule4_coef": len(outputvars) * [0],
                    "brule4_coef": len(unoutputvars) * [0]
                    }

    for i, j in enumerate(varslt["inputvars"]):
        if fenzi == j:
            obj_coeflt["xobj_coef"][i] = 1
        if fenmu == j:
            rule4_coeflt["xrule4_coef"][i] = 1

    for i, j in enumerate(varslt["outputvars"]):
        if fenzi == j:
            obj_coeflt["yobj_coef"][i] = 1
        if fenmu == j:
            rule4_coeflt["yrule4_coef"][i] = 1
    for i, j in enumerate(varslt["unoutputvars"]):
        if fenzi == j:
            obj_coeflt["bobj_coef"][i] = 1
        if fenmu == j:
            rule4_coeflt["brule4_coef"][i] = 1

    ## 判断分母是x，b or y，是x，b的，目标要加负号。
    if (fenmu in inputvars) or (fenmu in unoutputvars):
        neg_obj = True
    elif fenmu in outputvars:
        neg_obj = False

    return outputvars, inputvars, unoutputvars, obj_coeflt, rule4_coeflt,neg_obj


def split_MB(sent, sx, sy,level):
    inputvars = sent.split('=')[0].strip(' ')
    inputvars_np = inputvars.split('+')[0].strip(' ').split(' ')  ## 假设一定有不含污染的投入，为了简单点
    inputvars_p = inputvars.split('+')[1].strip(' ').split(' ')  ## 一定有含污染的投入

    outputvars = sent.split('=')[1].split(':')[0].strip(' ')
    try:  ## 期望产出中，给了加号
        outputvars_np = outputvars.split('+')[0].strip(' ').split(' ')
        outputvars_p = outputvars.split('+')[1].strip(' ').split(' ')
        if outputvars_np[0] == "":  ## 给了加号后，前面（含污染）是空的
            outputvars_np = None
        if outputvars_p[0] == "":  ## 给了加号后，后面（含污染）是空的
            outputvars_p = None

    except:  ## 期望产出中没有加号
        outputvars_np = outputvars.strip(' ').split(' ')  ## 默认所有都是不含污染
        if outputvars_np[0] == "":  ## 没有加号后，前面是空的，后面（含污染）是空的
            outputvars_np = None


        outputvars_p = None
    unoutputvars = sent.split('=')[1].split(':')[1].strip(' ').split(' ')  ## 一定有非期望产出

    if type(outputvars_np) == type(None):
        if type(outputvars_p) == type(None):
            n1, n2, n3, n4, n5 = len(inputvars_np), len(inputvars_p), 0, 0, len(unoutputvars)
        elif type(outputvars_p) != type(None):
            n1, n2, n3, n4, n5 = len(inputvars_np), len(inputvars_p), 0, len(outputvars_p), len(unoutputvars)

    elif type(outputvars_np) != type(None):
        if type(outputvars_p) == type(None):
            n1, n2, n3, n4, n5 = len(inputvars_np), len(inputvars_p), len(outputvars_np), 0, len(unoutputvars)
        elif type(outputvars_p) != type(None):
            n1, n2, n3, n4, n5 = len(inputvars_np), len(inputvars_p), len(outputvars_np), len(outputvars_p), len(
                unoutputvars)
    # print(np.array(sx).shape[0])

    if np.array(sx).shape[0] != n5:
        raise ValueError(
            "Number of lists in sx must be the same in length of b")
    # print(n1,np.array(sx)[0,0:n1],np.array(sx)[0,0:n1].all(0))

    if not np.array(sx)[0, n1:n1 + n2].any(0):
        raise ValueError(
            "Number of polluted input must be the same in the position of sx")

    if type(outputvars_np) != type(None):
        if type(outputvars_p) != type(None):
           if level >5:
               raise ValueError(
                   "There are input_np, input_p, output_np, output_p in your statement of sent, \n"
                   "so you can state at most 5 level in this model")

        elif type(outputvars_p) == type(None):
            if level > 4:
                raise ValueError(
                    "There are input_np, input_p, output_np in your statement of sent, \n"
                    "so you can state at most 4 level in this model")
    elif type(outputvars_np) == type(None):
        if type(outputvars_p) != type(None):
            if level > 4:
                raise ValueError(
                    "There are input_np, input_p, output_p in your statement of sent, \n"
                    "so you can state at most 4 level in this model")
        elif type(outputvars_p) == type(None):
            if level > 3:
                raise ValueError(
                    "There are input_np, input_p, output_p in your statement of sent, \n"
                    "so you can state at most 3 level in this model")
    return inputvars_np, inputvars_p, outputvars_np, outputvars_p, unoutputvars, sx, sy,level
