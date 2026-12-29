# Nebula electron file format

By "electron file format", we mean both the input format of primary electrons,
and the output format of detected electrons. It is a binary file format.

Each electron is described by nine numbers. The first seven are its x,y,z
coordinates (in nm), its direction vector (the length is not neccesarily one),
and the energy in eV. The last two numbers are integers that can be used to
"tag" an electron, and are free to choose by the user. If an electron creates a
secondary electron during the simulation, this secondary electron will get the
same two tags. For example, these tags can be used for the x and y pixel indices
of a SEM image.

The first seven numbers are supplied as 32-bit floating point numbers. The tags
are 32-bit signed integers. The endianness is the same as the system you are
running on.

If you are working with python, the relevant numpy datatype is the following:

```python
import numpy as np

electron_dtype = np.dtype([
    ('x',  '=f'),
    ('y',  '=f'),
    ('z',  '=f'),
    ('dx', '=f'),
    ('dy', '=f'),
    ('dz', '=f'),
    ('E',  '=f'),
    ('px', '=i'),
    ('py', '=i')])
```

Example scripts showing how to read and write electron files are provided with
the tutorials and in the [scripts repository](https://github.com/nebula-simulator/scripts).

### Alternate Version Datatypes

Apart from `nebula_cpu_mt`, there are also `nebula_cpu_edep`, `nebula_cpu_traj` and `nebula_cpu_SE_mode`. Their datatypes are slightly
different:

For energy deposition and trajectory nodes the datatype is for events, not detected electrons. You don't need a detector for these to be flushed
to output.

```python
# Energy Deposition Datatype
energy_dtype = np.dtype([
    ('x',  '=f'), 			# x position
	('y',  '=f'), 			# y position
	('z',  '=f'), 			# z position
    ('E',  '=f'), 			# Energy of electron before collision at position x, y, z (in eV)
    ('dE',  '=f'), 			# Energy loss (deV)
    ('px', '=i'), 			
	('py', '=i')]) 			# y pixel location of primary electron
```

```python
# Trajectories Datatype
trajectory_dtype = np.dtype([
        ('x',  '=f'), 		# x position
		('y',  '=f'), 		# y position
		('z',  '=f'), 		# z position
        ('E',  '=f'), 		# Energy of electron before collision at position x, y, z (in eV)
        ('dE',  '=f'), 		# Energy loss (deV)
        ('tag', '=i'), 		# Tag of primary
        ('pe', '=i'),  		# Parent edge id
        ('ce1', '=i'), 		# Child edge one
        ('ce2', '=i')])		# Child edge two 
```

For SE Mode the datatype is for detected electrons, which you need a detector for.

```python
# SE Mode Datatype
SE_mode_dtype = np.dtype([
            ('x',  '=f'), 	# x position
			('y',  '=f'), 	# y position
			('z',  '=f'), 	# z position
            ('dx', '=f'),   # x direction
			('dy', '=f'), 	# y direction
			('dz', '=f'), 	# z direction
            ('E',  '=f'),   # Energy
            ('sc', '=i'),   # Scatter counter
            ('px', '=i'), 	# x pixel location of primary electron
			('py', '=i')])  # y pixel location of primary electron
```

