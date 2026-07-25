import Optimized_CellStaggeredSpacing as cs
import matplotlib.pyplot as plt
import numpy as np

c = cs.CellStaggeredSpacing(26, 5, 1, 18.6e-3, 53.2e-3, uneven_stagger=False) #not 65.2 due to those parts being hidden by cell carraige

# ST=[] #Transverse Pitch
# SL=[] #Longitudinal Pitch
# x = 0.033
# while x < 0.046:
#     ST.append(x)
#     x = x + 0.0001
# x = 0.0118
# while x < .015:
#     SL.append(x)
#     x = x + 0.0001

# fig = plt.figure(figsize = (10,10))
# ax = plt.axes(projection='3d')
# X,Y = np.meshgrid(ST,SL)

# h=[]
# for j in SL:  # Outer loop for rows
#     row = []  # Create an empty row
#     for i in ST:  # Inner loop for columns
#         # v, p = c.known_h_and_spacing(73, i, j)
#         # row.append(v)  # Append an initial value (e.g., 0) to the row

#         hh, p = c.known_v_and_spacing(1.7, i, j)
#         # q = c.heat_transfer_rate(2.189, h, i)

#         row.append(hh/p)
#     h.append(row)  # Append the filled row to the main array
# #print(h)
# Z=np.array(h)

# surf = ax.plot_surface(X, Y, Z,  cmap = plt.cm.cividis)

# # ax.scatter(.028,.022,22692, color = "red", s=50)

# ax.set_xlabel('Transverse Pitch (m)', labelpad=20)
# ax.set_ylabel('Longitudinal Pitch (m)', labelpad=20)
# ax.set_zlabel('h/p', labelpad=20)
# ax.set_title('Cell Spacing vs h/p')

# plt.show()

q_req = .017 * ((62/5)**2)

t, l, inlet_v, h, p, _ = c.optimize_v_and_spacing([1, 5], [.041, .042], [.0139, .014], q_req, 60, 33, 33, None, .0001, .0001, .1)
print(f"max velocity: {c._v_max(.0186, t, l, inlet_v)}")
print()

q, outlet_temp = c.heat_transfer_rate(inlet_v, h, t, outlet_temp_report = True)

print(f"total q dissipated: {q}")

last_cell_temp = c.last_cell_test(t, inlet_v, h, q_temp_graph_by_row = True)

print(f"last cell temp: {last_cell_temp[-1][-1]}")
# print(f"q needed: {q_req}")
# print(f"outlet temperature: {outlet_temp}")

print(c._s_d(.0316, .0119))

cell_row = []
for i in range(26):
    cell_row.append(i+1)

plt.plot(cell_row, last_cell_temp[-1])
plt.title('Final Temperature of Cells by Row at End of Endurance')
plt.xlabel('Cell Row Number')
plt.ylabel('Temperature (C)')
plt.grid(True)
plt.show()

plt.plot(np.arange(0, 1802, 2), [row[-1] for row in last_cell_temp])
plt.title("Temperature over Time of Hottest Cell in Segment")
plt.xlabel("Time (s)")
plt.ylabel("Temperature (C)")
plt.grid(True)
plt.show()

# plt.plot(cell_row, outlet_temp_array)
# plt.title('Air Temperature per Cell by Row')
# plt.xlabel('Cell Row Number')
# plt.ylabel('T (C)')
# plt.grid(True)
# plt.show()

# h, p = c.known_v_and_spacing(1.3, .0225, .01725)
# print()
# print(f"h: {h}")
# print(f"p: {p}")
# q = c.heat_transfer_rate(1.3, h, .0225)
# print(f"q dissipated: {q}")
# print(f"q needed: {q_req}")

# print()
# print(f"h: {h}")
# print(f"p: {p}")

# inlet_v = 2.75
# print(f"v: {inlet_v}")
# print()

# t, l, _ = c.known_v_optimize_spacing(inlet_v, [.02, .025], [.0174, .025], q_req, .0001, .0001)
# h, p = c.known_v_and_spacing(inlet_v, t, l)
# print()
# print(f"h: {h}")
# print(f"p: {p}")
# print(f"max velocity: {c._v_max(.0186, .02, .0174, inlet_v)}")
# print()
#
# q = c.heat_transfer_rate(inlet_v, h, t)
# print(f"q dissipated: {q}")
# print(f"q needed: {q_req}")



# c.known_h_optimize_spacing(134,[.02, .03], [.0174, .03], .001, .001)
# v, p = c.known_h_and_spacing(134, .020, .0174)
# print(f"velocity: {v}")
# print(f"pressure drop: {p}")
# print(c.known_v_and_spacing(.2, .02, .0174))
# print(c._v_max(.0186, .02, .0174, v))
# print()
# q = c.heat_transfer_rate(v, 134, .025)
# print(f"q dissipated: {q}")
# print(f"q needed: {.017 * ((70/4)**2) * 24 * 4}")
