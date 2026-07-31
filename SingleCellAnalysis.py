import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import math
from scipy.optimize import minimize
from scipy.integrate import solve_ivp

class SingleCellAnalysis:
    def __init__(self ):
        self.current_measured = None #overwritten by test_data_grabber if the test data includes a current column
        self.voltage_measured = None #overwritten by test_data_grabber if the test data includes a voltage column, kept for reference/plotting only
        self.time_measured = None #overwritten by test_data_grabber; used to auto-detect simulation runtime once test data is loaded

    def cellProperties(self, cell_diameter, cell_height, cell_mass, cell_internal_resistance, current, time, loc):
        #Defining cell properties to be inputted
        self.cd = cell_diameter
        self.ch = cell_height
        self.cell_mass = cell_mass #mass of cells, kg
        self.cell_internal_resistance = cell_internal_resistance #internal resistance of cells, Ohm
        self.cellI = current #current through cells, A

        #properties kinda related to cell but not really
        self.time = time #time, s lowk not a cell property but wtv
        self.sensor_loc = loc #do I need this? Keep for now; important for not biasing data on top/bottom of cell

        #cell geometry
        self.area = math.pi*(self.cd/2)**2 #cross-sectional area of cells, m2
        self.circumference = 2*math.pi*(self.cd/2) #circumference of cells, m
        self.vol = self.area*self.ch #volume of cells, m3
        self.density = self.cell_mass/self.vol #density of cells, kg/m3

    def airProperties(self, air_density, air_thermal_conductivity, air_specific_heat_capacity, air_dynamic_viscosity, ambient_temp, air_velocity):
        #Defining air properties
        self.rho = air_density #kg/m3, air density, optional
        self.k = air_thermal_conductivity #W/mK, air thermal conductivity, optional
        self.c_p = air_specific_heat_capacity #J/kgC, air specific heat capacity, optional
        self.mu = air_dynamic_viscosity #Pa s, air dynamic viscosity, optional 
        self.amb_temp = ambient_temp #degrees celsius
        self.air_velo = air_velocity #m/s

        #Calculated values
        self.reynolds = (self.rho*self.air_velo*self.cd)/self.mu #Reynolds number, dimensionless characteristic length is cell diameter
        self.prandtl = (self.mu*self.c_p)/self.k #Prandtl number, dimensionless
        self.nusselt = self.nu(self.reynolds, self.prandtl) #calls function to calculate Nusselt number, dimensionless
        self.h = (self.nusselt*self.k)/self.cd #convective heat transfer coefficient, W/m2K
        

    def solver_setter (self, number_nodes =50):
        #FEA type meshing
        self.num_nodes = number_nodes
        self.dx = self.ch / number_nodes
        self.vx = self.vol / number_nodes #m3, volume of node-occupied space
        self.lat_sa_dx = self.circumference*self.dx #m2, lateral surface area of node-occupied space
        self.m_dx = self.vx*self.density #kg, mass of node
        self.r_per_node = self.cell_internal_resistance/number_nodes #resistance per node; multiplied by instantaneous current^2 in cell_simulation to get heat generation per node

    def nu(self, reynolds, prandtl):
        #Calculates Nusselt number based on Reynolds and Prandtl numbers; does it using hilpert correlation for a single cylinder in crossflow
        #Nu=C*Re^m*Pr^(1/3), where C, m, and n are constants based on Reynolds number range
        
        if self.air_velo==0:
            return 5 #conservative guess if no forced velocity of wind but still convection causing "natural buoyancy flow" so nusselt does not equal 1
        

        #These are unrealistic values for air so invalid if used as parameter
        if reynolds>400000 or reynolds<0.4:
            raise RuntimeError("Invalid Reynolds number")
        if prandtl<0.7 or prandtl>50:
            raise RuntimeError("Invalid Prandtl number")

        #Hilpert correlation for a single cylinder in crossflow
        if reynolds >= 40000:
            return 0.027*(reynolds**0.805)*(prandtl**(1/3))
        elif reynolds >= 4000 and reynolds < 40000:
            return 0.193*(reynolds**0.618)*(prandtl**(1/3))
        elif reynolds >= 40 and reynolds < 4000:
            return 0.683*(reynolds**0.466)*(prandtl**(1/3))
        elif reynolds >= 4 and reynolds < 40:
            return 0.911*(reynolds**0.385)*(prandtl**(1/3))
        else:
            return 0.989*(reynolds**0.330)*(prandtl**(1/3))

    "Data setter this is where sensors matter - change this if changing number of sensors"
    def test_data_grabber(self, filepath):
        "Grabs excel/csv data and fills arrays used to make best fitting curve "
        df = pd.read_csv(filepath) if str(filepath).lower().endswith('.csv') else pd.read_excel(filepath)

        self.time_measured = df.iloc[:, 0].to_numpy() #time from data
        self.temperature_measured = df.iloc[:, 1].to_numpy() #temperature from data

        #Voltage/current columns, if present - current is used for time-varying heat generation in cell_simulation, voltage is reference-only
        self.voltage_measured = df.iloc[:, 2].to_numpy() if df.shape[1] > 2 else None
        self.current_measured = df.iloc[:, 3].to_numpy() if df.shape[1] > 3 else None

        #Once we had all sensors irl change these variables
        self.temperature_measured2 = None
        self.temperature_measured3 = None
        self.temperature_measured4 = None
        self.temperature_measured5 = None

        self.time_measured = self.time_measured - self.time_measured[0] #gives you elapsed time and lets your curve start at zero
        self.amb_temp = self.temperature_measured[0] #first reading of temp is ambient temp assuming you let it reach thermal equilibrium before starting test

        if np.isnan(self.time_measured).any() or np.isnan(self.temperature_measured).any():
            raise RuntimeError("NaN values detected in data from excel sheet, ensure column height of data is the max height of sheet")

    @property
    def temp_sensor_loc(self):
        """
        Converts self.sensor_loc location code(s) into node index/indices for up to 5 sensors spanning the cell
        :param: self.sensor_loc, set in cellProperties - a location code (or list of up to 5 codes), each one of:
            -2 = bottom, -1 = lower-middle, 0 = middle, 1 = upper-middle, 2 = top
        :return: node index (or list of node indices, with None for unused sensor slots) into a num_nodes-sized array
        """
        def code_to_index(code):
            if code is None:
                return None
            if code not in (-2, -1, 0, 1, 2):
                raise RuntimeError("Invalid value for sensor_loc variable, should be -2, -1, 0, 1, or 2")
            return round((code + 2) / 4 * (self.num_nodes - 1))

        if isinstance(self.sensor_loc, (list, tuple)):
            return [code_to_index(code) for code in self.sensor_loc]
        return code_to_index(self.sensor_loc)

    "Solver"
    def cell_simulation(self, k, c):
        if math.isnan(k):
            raise RuntimeError("k value reached NaN, check guess function, input or excel sheet")
        elif math.isnan(c):
            raise RuntimeError("c value reached NaN, check guess function, input, or excel sheet")

        dx = self.dx
        runtime = self.time_measured[-1] if self.time_measured is not None else self.time #uses actual test duration from loaded data when available, otherwise falls back to the manually-set time
        num_nodes = self.num_nodes
        t_ambient = self.amb_temp
        r_per_node = self.r_per_node #resistance per node; combined with instantaneous current below to get heat generation per node
        lat_sa_sec = self.lat_sa_dx
        area = self.area
        m_sec = self.m_dx
        h = self.h

        xvals = dx*np.arange(0, num_nodes) #plotting from first node to last node

        def ivp_helper(t,temp):
            """
            returns dT/dt at each node per timestep to aid solve_ivp
            """
            if self.current_measured is not None:
                i_t = np.interp(t, self.time_measured, self.current_measured) #actual measured current at this instant, more accurate than assuming a constant current for the whole test
            else:
                i_t = self.cellI #fallback constant current if no measured current data was loaded
            p_sec = r_per_node * (i_t**2) #instantaneous heat generation per node

            dTdt = np.zeros_like(temp)
            dTdt[0] = (p_sec+h*(lat_sa_sec+area)*(t_ambient-temp[0])+(k*area/dx)*(temp[1]-temp[0]))/m_sec/c #updating temperature at top of cell
            dTdt[1:-1] = (p_sec+h*lat_sa_sec*(t_ambient-temp[1:-1])+(k*area/dx)*(temp[:-2]+temp[2:]-2*temp[1:-1]))/m_sec/c #updating temperature for interior nodes of cell
            dTdt[-1] = (p_sec+h*lat_sa_sec*(t_ambient-temp[-1])+(k*area/dx)*(temp[-2]+2*t_ambient-3*temp[-1]))/m_sec/c #updating temperature at bottom of cell
            return dTdt

        t_initial = np.full(num_nodes, t_ambient)
        sol = solve_ivp(ivp_helper, (0,runtime), t_initial) #builds transient solution where sol.t = timesteps and sol.y.T = temps(t, num_nodes)

        return xvals, sol.t, sol.y.T

    "Optimizer Methods for finding k and c given test data"
    def thermal_prop_guess(self, k_guess, c_guess, bounds = [(1,20),(100,15000)]):
        """
        Finds the best fitting thermal conductivity and specific heat capacity of cells
        :param k_guess: guess for cell thermal conductivity
        :param c_guess: guess of cell specific heat
        :return: best fitting k and c values with the test data
        """
        guess = np.array([k_guess,c_guess]) #guesses for thermal conductivity and specific heat capacity of cell
        answer = minimize(self.loss, guess, bounds = bounds, method = "Powell") #returns best fitting combo of thermal conductivity and heat capacity of cell using data
        return answer.x[0], answer.x[1]

    def loss(self, parameters):
        """
        helper for thermal_prop_guess
        :param parameters: initial guess for thermal conductivity and specific heat capacity of cell
        :return: least squares of curve, averaged across however many of the 5 sensors have data (smaller is a better fitting pair of values)
        """
        k_guess, c_guess = parameters

        _, time_vals, t_sim = self.cell_simulation(k_guess, c_guess) #run cell sim with guessed parameters

        location = self.temp_sensor_loc #node index (one sensor) or list of node indices (multiple sensors)
        if not isinstance(location, (list, tuple)):
            location = [location]

        measured_sensors = [self.temperature_measured, self.temperature_measured2, self.temperature_measured3, self.temperature_measured4, self.temperature_measured5]

        squared_errors = []
        for i, measured in enumerate(measured_sensors):
            if measured is None or i >= len(location) or location[i] is None:
                continue #skip sensor slots that have no data or no assigned location
            t_sim_interp = np.interp(self.time_measured, time_vals, t_sim[:, location[i]]) #converts data points in sim to same domain as test
            squared_errors.append(np.mean((t_sim_interp - measured)**2))

        return np.mean(squared_errors) #averages error across all active sensors

