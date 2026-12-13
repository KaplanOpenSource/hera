from decimal import Decimal
import h5py
import warnings
import time
import numpy as np
import os
import pandas as pd
from hera.toolkit import abstractToolkit
from hera import toolkitHome
from hera.datalayer.datahandler import getHandler
import pandas as pd
from calculator import volumetricParticleCalculator
import re

class volumetricParticleAnalysis:
    """
    Analysis layer for the VolumetricParticle toolkit.
    Provides methods for particle data extraction, grid generation (uniform and adaptive),
    and computation of volumetric metrics like concentration, second moment, and occupied volume.
    """

    def __init__(self, toolkit):
        """
        Initialize the analysis layer.

        Args:
            toolkit (VolumetricParticle): The parent toolkit instance.
        """
        self.toolkit = toolkit
        self.calculator = volumetricParticleCalculator()

    def _getParticles(self, t, i):

        return np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"origId.npy"),allow_pickle=True).astype(int).ravel(), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"globalPositions.npy"),allow_pickle=True), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"mass.npy"),allow_pickle=True).ravel(), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"age.npy"),allow_pickle=True).ravel(), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"sigma.npy"),allow_pickle=True).ravel(), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"TL.npy"),allow_pickle=True).ravel(), \
            np.load(os.path.join(self.toolkit.path,f"{float(t):g}",f"epsilon.npy"),allow_pickle=True).ravel()

    def get_uniform_grid(self, domain_edges, dxdydz, overwrite=False, **kwargs):
        """
        Resolves a uniform grid resource. Searches the database for a matching 
        fingerprint; if not found (or overwrite=True), computes and caches a new one.
        
        Args:
            domain_edges (list): [xmin, xmax, ymin, ymax, zmin, zmax].
            dxdydz (float|tuple): Voxel size (isotropic scalar or dx, dy, dz).
            overwrite (bool): If True, forces recalculation and DB update.
            **kwargs: Additional metadata for the fingerprint (e.g., source_id).
            
        Returns:
            CacheDocument: The document handle for the uniform grid.
        """
        # 1. Define the fingerprint for the database search
        fingerprint = {
            "domain_edges": domain_edges,
            "dxdydz": dxdydz,
            **kwargs
        }

        # 2. Try to retrieve from Database
        if not overwrite:
            docs = self.toolkit.getCacheDocuments(type=self.toolkit.UNIFORM_GRID, **fingerprint)
            if docs:
                return docs[0]

        # 3. Computation Logic (Merged from create_uniform_grid)
        xmin, xmax, ymin, ymax, zmin, zmax = domain_edges
        if isinstance(dxdydz, (int, float)):
            dx = dy = dz = float(dxdydz)
        else:
            dx, dy, dz = dxdydz

        # Use a fixed resolution by aligning to multiples of dx/dy/dz and extending beyond maxes
        ox = np.floor(xmin / dx) * dx
        nx = int(np.ceil((xmax - ox) / dx))
        x_edges = ox + np.arange(nx + 1) * dx

        oy = np.floor(ymin / dy) * dy
        ny = int(np.ceil((ymax - oy) / dy))
        y_edges = oy + np.arange(ny + 1) * dy

        oz = np.floor(zmin / dz) * dz
        nz = int(np.ceil((zmax - oz) / dz))
        z_edges = oz + np.arange(nz + 1) * dz

        grid_data = [x_edges, y_edges, z_edges]

        # 4. Resolve unique path and save via Handler
        default_path = os.path.join(self.toolkit.path, self.toolkit.uniformGridFileName)
        filepath = default_path if overwrite else self.toolkit._get_unique_path(default_path)

        handler = getHandler(self.toolkit.UNIFORM_GRID)
        handler.saveData(resource=grid_data, fileName=filepath)

        # 5. Register and return the document
        doc = self.toolkit.addCacheDocument(
            type=self.toolkit.UNIFORM_GRID,
            resource=filepath,
            dataFormat=self.toolkit.UNIFORM_GRID,
            desc=fingerprint
        )
        return doc

    def get_fixed_res_adaptive_grid(self, df=None, dxdydz=0.01, n_blocks_x=10, domain_edges=None,
            buffer=0.10, overwrite=False, **kwargs):
        """
        Adaptive grid with fixed resolution, where only the Y and Z bounds adapt per X-block.
        """
        if isinstance(dxdydz, (int, float)):
            dx = dy = dz = float(dxdydz)
        else:
            dx, dy, dz = dxdydz

        fingerprint = {
            "dxdydz": dxdydz,
            "n_blocks_x": n_blocks_x,
            "buffer": buffer,
            **kwargs
        }
        default_path = os.path.join(self.toolkit.path, self.toolkit.adaptiveGridFileName)
        filepath = default_path if overwrite else self.toolkit._get_unique_path(default_path)

        docs = self.toolkit.getCacheDocuments(type=self.toolkit.ADAPTIVE_GRID, **fingerprint)
        if docs and not overwrite:
            return docs

        if df is None:
            raise ValueError("Dataframe 'df' must be provided to compute the adaptive grid.")

        if domain_edges is None:
            mins = df[['x', 'y', 'z']].min().compute()
            maxs = df[['x', 'y', 'z']].max().compute()
            global_x_min, global_x_max = mins['x'], maxs['x']
            global_y_min, global_y_max = mins['y'], maxs['y']
            global_z_min, global_z_max = mins['z'], maxs['z']
        else:
            global_x_min, global_x_max, global_y_min, global_y_max, global_z_min, global_z_max = domain_edges

        global_origin = np.floor(np.array([global_x_min, global_y_min, global_z_min]) / dx) * dx

        # Define a global X grid with resolution dx, extending beyond xmax if needed
        nx = int(np.ceil((global_x_max - global_origin[0]) / dx))
        global_x_edges = global_origin[0] + np.arange(nx + 1) * dx

        # Indices to split the nx cells into n_blocks_x blocks
        if n_blocks_x > nx:
            warnings.warn(f"n_blocks_x ({n_blocks_x}) is larger than the total number of cells nx ({nx}). Reducing n_blocks_x to {nx}.")
            n_blocks_x = nx
        split_indices = np.linspace(0, nx, n_blocks_x + 1).astype(int)
        block_boundaries = global_x_edges[split_indices]

        # Assign particles to blocks based on the block boundaries
        def assign_block(pdf):
            # Clip to ensure all particles fall within [0, n_blocks_x - 1]
            pdf['block_id'] = np.clip(np.digitize(pdf['x'], block_boundaries) - 1, 0, n_blocks_x - 1)
            return pdf

        df_with_id = df.map_partitions(assign_block)
        block_stats = df_with_id.groupby('block_id')[['y', 'z']].agg(['min', 'max']).compute()

        master_results = []
        for idx in range(n_blocks_x):
            # X edges for this block are the subset of the global X grid
            start_idx = split_indices[idx]
            end_idx = split_indices[idx+1]
            block_x_edges = global_x_edges[start_idx : end_idx + 1]

            # Ensure the block has at least one cell (should be true if nx >= n_blocks_x)
            if len(block_x_edges) < 2:
                # In the unlikely case of a block with no cells, we create a dummy range
                # to avoid histogramdd failing, though this block will have no particles.
                block_x_edges = np.array([block_boundaries[idx], block_boundaries[idx+1]])

            if idx not in block_stats.index:
                b_y_min, b_y_max = global_y_min, global_y_max
                b_z_min, b_z_max = global_z_min, global_z_max
            else:
                row = block_stats.loc[idx]
                b_y_min, b_y_max = row[('y', 'min')], row[('y', 'max')]
                b_z_min, b_z_max = row[('z', 'min')], row[('z', 'max')]

            # Y alignment
            y_span = max(b_y_max - b_y_min, dy)
            y_center = 0.5 * (b_y_min + b_y_max)
            buffered_y_span = y_span * (1.0 + buffer)
            y_min_buf, y_max_buf = y_center - 0.5 * buffered_y_span, y_center + 0.5 * buffered_y_span
            y_start_aligned = global_origin[1] + np.floor((y_min_buf - global_origin[1]) / dy) * dy
            num_y_cells = max(1, int(np.ceil((y_max_buf - y_start_aligned) / dy)))
            y_edges = y_start_aligned + np.arange(num_y_cells + 1) * dy

            # Z alignment
            z_span = max(b_z_max - b_z_min, dz)
            z_center = 0.5 * (b_z_min + b_z_max)
            buffered_z_span = z_span * (1.0 + buffer)
            z_min_buf, z_max_buf = z_center - 0.5 * buffered_z_span, z_center + 0.5 * buffered_z_span
            z_start_aligned = global_origin[2] + np.floor((z_min_buf - global_origin[2]) / dz) * dz
            num_z_cells = max(1, int(np.ceil((z_max_buf - z_start_aligned) / dz)))
            z_edges = z_start_aligned + np.arange(num_z_cells + 1) * dz

            if domain_edges is not None:
                y_edges = np.unique(np.clip(y_edges, global_y_min, global_y_max))
                z_edges = np.unique(np.clip(z_edges, global_z_min, global_z_max))
                if len(y_edges) < 2: y_edges = np.array([global_y_min, global_y_min + dy])
                if len(z_edges) < 2: z_edges = np.array([global_z_min, global_z_min + dz])

            master_results.append({
                'x_edges': block_x_edges,
                'y_edges': y_edges,
                'z_edges': z_edges,
                'voxel_size': dx # voxel_size usually implies isotropic, here just a marker
            })

        handler = getHandler(self.toolkit.ADAPTIVE_GRID)
        handler.saveData(resource=master_results, fileName=filepath)
        if not docs:
            docs = [self.toolkit.addCacheDocument(
                type=self.toolkit.ADAPTIVE_GRID,
                resource=filepath,
                dataFormat=self.toolkit.ADAPTIVE_GRID,
                desc=fingerprint
            )]
        return docs

    def _scaleExceedingVolumes(self, positions, vol_active, occupied_volumes, grid, block_indices=None, valid_mask=None):
        """
        Scales down particle volumes if the occupied volume fraction in their
        respective grid cell exceeds 1.0. Also clamps the occupied volume grid to [0, 1].
        """
        is_uniform = (isinstance(grid, (list, tuple)) and len(grid) == 3 and not isinstance(grid[0], dict))
        if is_uniform:
            x_edges, y_edges, z_edges = grid
            ix, iy, iz = np.digitize(positions[:, 0], x_edges)-1, \
                np.digitize(positions[:, 1], y_edges)-1, np.digitize(positions[:, 2], z_edges)-1
            valid = (ix >= 0) & (ix < occupied_volumes.shape[0]) & (iy >= 0) & \
                    (iy < occupied_volumes.shape[1]) & (iz >= 0) & (iz < occupied_volumes.shape[2])
            particle_occ = np.ones(len(positions))
            particle_occ[valid] = occupied_volumes[ix[valid], iy[valid], iz[valid]]
            exceed_mask = valid & (particle_occ > 1.0)
            if np.any(exceed_mask):
                vol_active[exceed_mask] *= (1.0 / particle_occ[exceed_mask])
            return np.minimum(occupied_volumes, 1.0)
        else:
            # Use pre-calculated block assignment if available
            if block_indices is None or valid_mask is None:
                x_bounds = np.array([b['x_edges'][0] for b in grid] + [grid[-1]['x_edges'][-1]])
                block_indices = np.digitize(positions[:, 0], x_bounds) - 1
                block_indices[positions[:, 0] == x_bounds[-1]] = len(grid) - 1
                valid_mask = (block_indices >= 0) & (block_indices < len(grid))

            clamped_occ_list = []
            for slice_idx, block_grid in enumerate(occupied_volumes):
                block_info = grid[slice_idx]
                x_edges, y_edges, z_edges = block_info['x_edges'], block_info['y_edges'], block_info['z_edges']

                in_block = (block_indices == slice_idx) & valid_mask
                if not np.any(in_block):
                    clamped_occ_list.append(np.minimum(block_grid, 1.0))
                    continue

                block_pos = positions[in_block]
                # Use searchsorted instead of digitize for faster local mapping
                ix = np.searchsorted(x_edges, block_pos[:, 0], side='right') - 1
                iy = np.searchsorted(y_edges, block_pos[:, 1], side='right') - 1
                iz = np.searchsorted(z_edges, block_pos[:, 2], side='right') - 1

                valid_mask_local = (ix >= 0) & (ix < block_grid.shape[0]) & \
                                  (iy >= 0) & (iy < block_grid.shape[1]) & \
                                  (iz >= 0) & (iz < block_grid.shape[2])

                if np.any(valid_mask_local):
                    p_occ = block_grid[ix[valid_mask_local], iy[valid_mask_local], iz[valid_mask_local]]
                    exceed_mask_local = p_occ > 1.0
                    if np.any(exceed_mask_local):
                        # Map local indices back to global vol_active
                        all_indices = np.where(in_block)[0]
                        valid_indices = all_indices[valid_mask_local]
                        exceed_indices = valid_indices[exceed_mask_local]
                        vol_active[exceed_indices] *= (1.0 / p_occ[exceed_mask_local])

                clamped_occ_list.append(np.minimum(block_grid, 1.0))
            return clamped_occ_list
    
    def preProcessCase(self, nTimesteps):

        self.__getattribute__(f"_preProcessCase_{self.toolkit.source}")(nTimesteps)

    def _preProcessCase_openFOAM(self, nTimesteps):

        def read_foam_field(filename):
            with open(filename, 'r') as f:
                lines = f.readlines()

            for i, line in enumerate(lines):
                match = re.fullmatch(r'\s*(\d+)(?:\s*\{(.*)\})?\s*', line)

                if match:
                    N = int(match.group(1))
                    value = match.group(2)

                    if value is not None:
                        # Uniform field
                        value = value.strip().strip('()')
                        values = np.fromstring(value, sep=' ')
                        return np.tile(values, (N, 1)) if len(values) > 1 else np.full(N, values[0])

                    # Explicit field
                    data = lines[i+1:]
                    if data[0].strip() == '(':
                        data = data[1:]

                    return np.fromstring(' '.join(data[:N]).replace('(', '').replace(')', ''), sep=' ').reshape(N, -1)

        for i in range(1, nTimesteps+1):
            t = Decimal(format(i * self.toolkit.dt, '.12g')).normalize()
            for field in ["origId","globalPositions","mass","age","TL","sigma","epsilon"]:
                np.save(os.path.join(self.toolkit.path,f"{float(t):g}",f"{field}.npy"), \
                        read_foam_field(os.path.join(self.toolkit.path, f"{float(t):g}", "lagrangian", "kinematicCloud", field)))
            print(f"Processed time step {i}")

    def _preProcessCase_FORTRAN(self, nTimesteps):

        for i in range(1, nTimesteps+1):
            t = Decimal(format(i * self.toolkit.dt, '.12g')).normalize()
            os.makedirs(os.path.join(self.toolkit.path,f"{float(t):g}"), exist_ok=True)
            data = pd.read_csv(os.path.join(self.toolkit.path, f"tozaot/machsan/OUTP3d03_3_{i:05d}"),
                            names = ["origId","mass","age","x","y","z"], sep='\s+')
            data_turb = pd.read_csv(os.path.join(self.toolkit.path, f"tozaot/machsan/OUTTurbProp03_3_{i:05d}"),
                            names = ["sigma","TL","epsilon"], sep='\s+')
            for field in ["mass","age"]:
                np.save(os.path.join(self.toolkit.path,f"{float(t):g}",f"{field}.npy"), data[field].values)
            for field in ["TL","sigma","epsilon"]:
                np.save(os.path.join(self.toolkit.path,f"{float(t):g}",f"{field}.npy"), data_turb[field].values)
            np.save(os.path.join(self.toolkit.path,f"{float(t):g}","origId.npy"), data["origId"].values.astype(int))
            np.save(os.path.join(self.toolkit.path,f"{float(t):g}",f"globalPositions.npy"), data[['x', 'y', 'z']].values)
            print(f"Processed time step {i}")

    def _save_interval(self, f, t_str, n_steps, is_uniform, occupied_blocks, block_accumulators, uniform_accumulator=None):
        """
        Saves the temporal average of the second moment for the current interval.
        
        Structure:
        - Uniform: t_str is the dataset itself.
        - Adaptive: t_str is a group containing 'slice_xxx' datasets.
        """
        if n_steps == 0:
            return

        if is_uniform:
            if uniform_accumulator is None:
                return

            # 1. Compute average in-place
            np.divide(uniform_accumulator, n_steps, out=uniform_accumulator)

            # 2. Save directly as the time step entry (no sub-group/sub-dataset)
            if t_str in f:
                del f[t_str]

            f.create_dataset(t_str, data=uniform_accumulator, compression="lzf")

            # 3. Reset for next interval
            uniform_accumulator.fill(0)

        else:
            if not occupied_blocks:
                return

            # For adaptive, t_str must remain a group to hold multiple slices
            grp_t = f.require_group(t_str)

            for idx in sorted(occupied_blocks):
                sm_arr = block_accumulators[idx]
                slice_name = f"slice_{idx:03d}"

                # 1. Compute average in-place
                np.divide(sm_arr, n_steps, out=sm_arr)

                # 2. Save as a dataset inside the t_str group
                if slice_name in grp_t:
                    del grp_t[slice_name]

                grp_t.create_dataset(slice_name, data=sm_arr, compression="lzf")

                # 3. Reset for next interval
                sm_arr.fill(0)

            occupied_blocks.clear()

    def calculate(self, grid_doc, nParticles, nTimesteps, initialVolume, sigma0,
                Cr=0.3, mu=0.47, Cphi=1, savedt=1, fileName=None, tm_mode='mean',
                printEvery=100, overwrite=False, savetm=None, saveke=None, **kwargs):
        """
        Calculate volumetric particle metrics and save temporal averages.
        Saves averages every `savedt` timesteps:
            concentration
            second_moment

        For adaptive grids, unoccupied blocks contribute zero to the
        temporal averages.

        A final incomplete averaging interval is also saved.
        """

        existing_C = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID, 
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=1, path=self.toolkit.path)
        import pdb
        pdb.set_trace()
        if not existing_C:
            grid = grid_doc.getData()
            is_uniform = (isinstance(grid, (list, tuple)) and len(grid) == 3 and not isinstance(grid[0], dict))
            grid_file = os.path.join(self.toolkit.path, self.toolkit.concentrationGridFileName)
            grid_file = self.toolkit._get_unique_path(grid_file)
            mapping_file = os.path.join(self.toolkit.path, self.toolkit.concentrationMappingFileName)
            mapping_file = self.toolkit._get_unique_path(mapping_file)

            with h5py.File(grid_file, "w") as f_grid, h5py.File(mapping_file, "w") as f_map:
                for i in range(1, nTimesteps + 1):

                    t = Decimal(format(i * self.toolkit.dt, ".12g")).normalize()
                    t_str = f"{float(t):g}"

                    # --- Particle loading ---

                    (
                        active_ids,
                        positions,
                        mass,
                        age,
                        sigma_sqrd,
                        particlesTL,
                        particlesEpsilon
                    ) = self._getParticles(t, i)

                    # Empty timesteps still count towards savedt.
                    if len(active_ids) > 0:

                        block_indices = None
                        valid_mask = None

                        if not is_uniform:

                            x_bounds = np.array([b["x_edges"][0] for b in grid] + [grid[-1]["x_edges"][-1]])

                            block_indices = np.digitize(positions[:, 0], x_bounds) - 1
                            block_indices[positions[:, 0] == x_bounds[-1]] = len(grid) - 1
                            valid_mask = ((block_indices >= 0) & (block_indices < len(grid)))

                        results, phi_mean = (
                            self.calculator.calculateConcentration(
                                positions,
                                mass,
                                grid,
                                block_indices=block_indices,
                                valid_mask=valid_mask
                            )
                        )

                        # Save grid and mapping
                        if is_uniform:
                            f_grid.create_dataset(t_str, data=results, compression="lzf")
                        else:
                            grid_grp = f_grid.create_group(t_str)
                            for idx, res in enumerate(results):
                                grid_grp.create_dataset(f"slice_{idx:03d}", data=res, compression="lzf")
                        f_map.create_dataset(t_str, data=phi_mean, compression="lzf")

                    if i % printEvery == 0:
                        print(f"Completed concentration calculation timestep {i} (t={t})")

            self.toolkit.addCacheDocument(
                    type=self.toolkit.CONCENTRATION_GRID,
                    resource=grid_file,
                    dataFormat="h5",
                    desc=dict(grid_params=grid_doc.desc, nTimesteps=nTimesteps,
                              savedt=1, path=self.toolkit.path)
                )
            self.toolkit.addCacheDocument(
                    type=self.toolkit.CONCENTRATION_MAPPING,
                    resource=mapping_file,
                    dataFormat="h5",
                    desc=dict(grid_params=grid_doc.desc, nTimesteps=nTimesteps,
                              path=self.toolkit.path)
                )

        return self.__getattribute__(f"_calculate_{self.toolkit.model}")(
                grid_doc=grid_doc, nParticles=nParticles, nTimesteps=nTimesteps, initialVolume=initialVolume, sigma0=sigma0,
                Cr=Cr, mu=mu, Cphi=Cphi, savedt=savedt, fileName=fileName, tm_mode=tm_mode,
                printEvery=printEvery, overwrite=overwrite, savetm=savetm, saveke=saveke, **kwargs)

    def _calculate_VPA(self, grid_doc, nParticles, nTimesteps, initialVolume, sigma0,
                Cr=0.3, mu=0.47, Cphi=1, savedt=1,
                scale_exceeding_volumes=True, tm_mode='mean',
                printEvery=100, overwrite=False, savetm=None, saveke=None, **kwargs):

        # ---------------------------------------------------------
        # 1. Initialization
        # ---------------------------------------------------------

        if not isinstance(savedt, (int, np.integer)) or savedt < 1:
            raise ValueError("savedt must be a positive integer")

        grid = grid_doc.getData()
        is_uniform = (isinstance(grid, (list, tuple)) and len(grid) == 3 and not isinstance(grid[0], dict))
        results_file = os.path.join(self.toolkit.path, self.toolkit.secondMomentFileName)
        results_file = self.toolkit._get_unique_path(results_file)

        sim_fingerprint = {
            "grid_params": grid_doc.desc,
            "physics": {
                "dt": self.toolkit.dt,
                "initialVolume": initialVolume,
                "sigma0": sigma0,
                "Cr": Cr,
                "mu": mu,
                "Cphi": Cphi,
            },
            "config": {
                "nParticles": nParticles,
                "nTimesteps": nTimesteps,
                "savedt": savedt,
                "scale_exceeding_volumes": scale_exceeding_volumes,
                "tm_mode": tm_mode,
                "model": "VPA"
            },
            **kwargs
        }

        existing_C = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=savedt, path=self.toolkit.path)
        existing_sims = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)

        if existing_sims:
            if overwrite:
                results_file = existing_sims[0]["desc"]["config"]["results_file"]
            else:
                print(f"Found existing document: {existing_sims[0].resource}")
                return existing_C, existing_sims
        else:
            # test if there is a non-averaged doc
            if not existing_C:
                grid_file = os.path.join(self.toolkit.path, self.toolkit.concentrationGridFileName)
                grid_file = self.toolkit._get_unique_path(grid_file)
                self._average_grid_data(
                    input_path=self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                        grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=1, path=self.toolkit.path)[0]["resource"], 
                    savedt=savedt, 
                    output_filename=grid_file, 
                    doc_dype=self.toolkit.CONCENTRATION_GRID,
                    grid_params=grid_doc.desc, 
                    nTimesteps=nTimesteps)
                existing_C = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=savedt, path=self.toolkit.path)

            sim_fingerprint["config"]["savedt"] = 1
            existing_sims_1 = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)
            sim_fingerprint["config"]["savedt"] = savedt
            if existing_sims_1:
                self._average_grid_data(
                    input_path=existing_sims_1[0]["resource"], 
                    output_filename=results_file, 
                    doc_dype=self.toolkit.SECOND_MOMENT_GRID,
                    **sim_fingerprint)
                existing_sims = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)
                return existing_C, existing_sims

        sim_fingerprint["config"]["results_file"] = results_file

        sigma0_sqrd = sigma0**2
        volume = np.ones(nParticles) * initialVolume
        d_r_sqrd = np.ones(nParticles) * sigma0_sqrd
        sigma_r_sqrd = np.ones(nParticles) * sigma0_sqrd
        t0 = np.zeros(nParticles)

        # ---------------------------------------------------------
        # 2. Accumulator initialization
        # ---------------------------------------------------------

        uniform_accumulator = None

        # Adaptive grids: allocate only when a block first becomes occupied.
        block_accumulators = {} if not is_uniform else None

        # Blocks that received particles during the current averaging interval.
        # This avoids scanning all accumulator arrays when saving.
        occupied_blocks = set()

        interval_steps = 0
        map_path = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_MAPPING,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, path=self.toolkit.path)[0]["resource"]
        # ---------------------------------------------------------
        # 3. Main computation loop
        # ---------------------------------------------------------

        with h5py.File(results_file, "w") as f:

            for i in range(1, nTimesteps + 1):

                t = Decimal(format(i * self.toolkit.dt, ".12g")).normalize()
                t_str = f"{float(t):g}"
                savetm_ = savetm if savetm is None else os.path.join(self.toolkit.path, t_str, f"{savetm}.npy")
                saveke_ = saveke if saveke is None else os.path.join(self.toolkit.path, t_str, f"{saveke}.npy")

                # --- Particle loading ---

                (
                    active_ids,
                    positions,
                    mass,
                    age,
                    sigma_sqrd,
                    particlesTL,
                    particlesEpsilon
                ) = self._getParticles(t, i)

                # Empty timesteps still count towards savedt.
                if len(active_ids) > 0:

                    # --- State extraction ---

                    vol_active = volume[active_ids]
                    d_r_active = d_r_sqrd[active_ids]
                    sig_r_active = sigma_r_sqrd[active_ids]
                    t0_active = t0[active_ids]

                    # --- Adaptive block assignment ---

                    block_indices = None
                    valid_mask = None

                    if not is_uniform:

                        x_bounds = np.array([b["x_edges"][0] for b in grid] + [grid[-1]["x_edges"][-1]])

                        block_indices = np.digitize(positions[:, 0], x_bounds) - 1
                        block_indices[positions[:, 0] == x_bounds[-1]] = len(grid) - 1
                        valid_mask = ((block_indices >= 0) & (block_indices < len(grid)))

                    # --- STEP 1: Concentration ---

                    with h5py.File(map_path, "r") as f_map:
                        phi_mean = f_map[t_str][:]

                    # --- STEP 2: Physics and volume evolution ---

                    t0_active, d_r_active, sig_r_active, tm = self.calculator.updatePhysicsState(
                        t0_active=t0_active,
                        d_r_active=d_r_active,
                        sig_r_active=sig_r_active,
                        sigma0_sqrd=sigma0_sqrd,
                        Cr=Cr,
                        mu=mu,
                        Cphi=Cphi,
                        dt=self.toolkit.dt,
                        particlesEpsilon=particlesEpsilon,
                        age=age,
                        sigma_sqrd=sigma_sqrd,
                        particlesTL=particlesTL,
                        warn=True,
                        savetm=savetm_, saveke=saveke_
                    )

                    tm = self.calculator.adjustTmByCell(
                        positions, tm, grid,
                        block_indices=block_indices,
                        valid_mask=valid_mask,
                        mode=tm_mode
                    )

                    phi = mass / vol_active
                    delta_phi = (-self.toolkit.dt * (phi - phi_mean) / tm)

                    vol_active = (vol_active * phi / (phi + delta_phi))

                    # --- STEP 3: Occupied volume and scaling ---

                    if scale_exceeding_volumes:
                        occupied_volumes = (
                            self.calculator.calculateOccupiedVolume(
                                positions,
                                vol_active,
                                grid,
                                block_indices=block_indices,
                                valid_mask=valid_mask
                            )
                        )
                        occupied_volumes = self._scaleExceedingVolumes(
                            positions,
                            vol_active,
                            occupied_volumes,
                            grid,
                            block_indices=block_indices,
                            valid_mask=valid_mask
                        )

                    # --- STEP 4: Second moment ---

                    second_moments = (
                        self.calculator.calculateSecondMoment(
                            positions,
                            mass,
                            vol_active,
                            grid,
                            block_indices=block_indices,
                            valid_mask=valid_mask
                        )
                    )

                    # --- Update particle states ---

                    volume[active_ids] = vol_active
                    d_r_sqrd[active_ids] = d_r_active
                    sigma_r_sqrd[active_ids] = sig_r_active
                    t0[active_ids] = t0_active

                    # -------------------------------------------------
                    # STEP 5: Accumulate second moment fields
                    # -------------------------------------------------

                    if is_uniform:
                        if uniform_accumulator is None:
                            # Initialize with zeros based on the shape of the first result
                            uniform_accumulator = np.zeros_like(second_moments)

                        # Direct NumPy addition (in-place)
                        np.add(uniform_accumulator, second_moments, out=uniform_accumulator)
                    else:
                        for idx, sm_block in enumerate(second_moments):
                            # An unoccupied block (all zeros) is skipped to save memory/time
                            if not np.any(sm_block):
                                continue

                            if idx not in block_accumulators:
                                block_accumulators[idx] = np.zeros_like(sm_block)

                            # Direct NumPy addition (in-place)
                            np.add(block_accumulators[idx], sm_block, out=block_accumulators[idx])
                            occupied_blocks.add(idx)

                # -------------------------------------------------
                # STEP 6: Interval management and saving
                # -------------------------------------------------

                interval_steps += 1
                if interval_steps == savedt:
                    # Pass the uniform_accumulator explicitly to the save function
                    self._save_interval(f, t_str, interval_steps, is_uniform,
                                        occupied_blocks, block_accumulators,
                                        uniform_accumulator=uniform_accumulator)
                    interval_steps = 0

                if i % printEvery == 0:
                    print(f"Completed timestep {i} (t={t})")

            # ---------------------------------------------------------
            # 4. Save final incomplete interval
            # ---------------------------------------------------------

            if interval_steps > 0:
                self._save_interval(f, t_str, interval_steps, is_uniform, occupied_blocks, block_accumulators)

        # ---------------------------------------------------------
        # 5. Finalize
        # ---------------------------------------------------------

        if not existing_sims:
            existing_sims = [
                self.toolkit.addCacheDocument(
                    type=self.toolkit.SECOND_MOMENT_GRID,
                    resource=results_file,
                    dataFormat="h5",
                    desc=sim_fingerprint
                )
            ]

        return existing_C, existing_sims

    def _extract_profile_data(self, master_grid, conc_res, sm_res, profile_dim, fixed_dim1, val1, fixed_dim2, val2):
        """
        Internal helper to extract 1D profile data. 
        Handles both raw arrays and dictionary-wrapped arrays (from Max Grid docs).
        """
        def get_range(val):
            is_range = isinstance(val, (list, tuple, np.ndarray)) and len(val) == 2
            low, high = (val[0], val[1]) if is_range else (val, val)
            if low > high: low, high = high, low
            return low, high, is_range

        low1, high1, is_range1 = get_range(val1)
        low2, high2, is_range2 = get_range(val2)

        is_adaptive = isinstance(conc_res, list)
        raw_profiles = []
        edges_list = []

        grid_iterator = master_grid if is_adaptive else [master_grid]
        conc_iterator = conc_res if is_adaptive else [conc_res]
        sm_iterator = sm_res if is_adaptive else [sm_res]

        for idx, slice_info in enumerate(grid_iterator):
            if is_adaptive:
                edges_map = {'x': slice_info.get('x_edges'), 'y': slice_info.get('y_edges'), 'z': slice_info.get('z_edges')}
                c_val = conc_iterator[idx]
                s_val = sm_iterator[idx] if sm_iterator else None
            else:
                edges_map = {'x': slice_info[0], 'y': slice_info[1], 'z': slice_info[2]}
                c_val = conc_iterator[0]
                s_val = sm_iterator[0] if sm_iterator else None

            # --- UNWRAP DICTIONARIES ---
            # If the data is {"concentration": array}, extract the array
            conc_grid = c_val['concentration'] if isinstance(c_val, dict) else c_val
            sec_grid = s_val['second_moment'] if isinstance(s_val, dict) else s_val

            if conc_grid is None: continue
            if any(v is None for v in edges_map.values()): continue

            def find_matching(dim_name, l, h, is_rng):
                edges = edges_map[dim_name]
                matches = []
                for i in range(len(edges) - 1):
                    if not is_rng:
                        if edges[i] <= l < edges[i+1] or (i == len(edges)-2 and l == edges[-1]):
                            matches.append(i)
                    elif not (edges[i+1] <= l or edges[i] >= h):
                        matches.append(i)
                return matches

            match1 = find_matching(fixed_dim1, low1, high1, is_range1)
            match2 = find_matching(fixed_dim2, low2, high2, is_range2)
            if not match1 or not match2: continue

            prof_edges = edges_map[profile_dim]
            n_prof = len(prof_edges) - 1
            s_conc = np.full(n_prof, np.nan)
            s_sec = np.full(n_prof, np.nan)

            for ip in range(n_prof):
                vals_c, vals_s= [], []
                for i1 in match1:
                    for i2 in match2:
                        coords = {'x': 0, 'y': 1, 'z': 2}
                        idx_map = [0, 0, 0]
                        idx_map[coords[profile_dim]] = ip
                        idx_map[coords[fixed_dim1]] = i1
                        idx_map[coords[fixed_dim2]] = i2
                        c_idx = tuple(idx_map)
                        if 0 <= c_idx[0] < conc_grid.shape[0] and 0 <= c_idx[1] < conc_grid.shape[1] and 0 <= c_idx[2] < conc_grid.shape[2]:
                            vals_c.append(conc_grid[c_idx])
                            if sec_grid is not None and 0 <= c_idx[0] < sec_grid.shape[0] and 0 <= c_idx[1] < sec_grid.shape[1] and 0 <= c_idx[2] < sec_grid.shape[2]:
                                vals_s.append(sec_grid[c_idx])

                if vals_c:
                    s_conc[ip] = np.nanmean(vals_c)
                    if sec_grid is not None: s_sec[ip] = np.nanmean(vals_s) if vals_s else np.nan

            raw_profiles.append({'edges': prof_edges, 'conc': s_conc, 'sec': s_sec})
            edges_list.append(prof_edges)

        if not raw_profiles: return (np.array([]), np.array([]))

        # Create a global reference grid spanning the entire domain at the coarsest resolution
        all_edges_flat = np.concatenate(edges_list)
        global_min, global_max = np.min(all_edges_flat), np.max(all_edges_flat)
        coarsest_res = max([np.mean(np.diff(e)) for e in edges_list])

        ref_edges = np.arange(global_min, global_max + coarsest_res, coarsest_res)
        ref_edges[-1] = global_max
        ref_centers = 0.5 * (ref_edges[:-1] + ref_edges[1:])

        collected_c, collected_s = [], []
        for prof in raw_profiles:
            e_p = prof['edges']
            if np.array_equal(e_p, ref_edges):
                collected_c.append(prof['conc']); collected_s.append(prof['sec'])
            else:
                c_res, s_res = np.full_like(ref_centers, np.nan), np.full_like(ref_centers, np.nan)
                centers_p, dp = 0.5 * (e_p[:-1] + e_p[1:]), np.diff(e_p)
                for i_ref in range(len(ref_edges) - 1):
                    mi, ma = ref_edges[i_ref], ref_edges[i_ref + 1]
                    mask = (centers_p >= mi) & (centers_p < ma)
                    if np.any(mask):
                        w = dp[mask]
                        c_res[i_ref] = np.sum(prof['conc'][mask] * w) / np.sum(w)
                        s_res[i_ref] = np.sum(prof['sec'][mask] * w) / np.sum(w)

                collected_c.append(c_res); collected_s.append(s_res)

        avg_c, avg_s = np.nanmean(collected_c, axis=0), np.nanmean(collected_s, axis=0)

        return ref_centers, avg_c, avg_s

    def _extract_slice_data(self, master_grid, conc_res, sm_res, fixed_dim, fixed_val):
        """
        Internal helper to extract 2D slice data.
        Handles both raw arrays and dictionary-wrapped arrays.
        """
        is_range = isinstance(fixed_val, (list, tuple, np.ndarray)) and len(fixed_val) == 2
        low, high = (fixed_val[0], fixed_val[1]) if is_range else (fixed_val, fixed_val)
        if low > high: low, high = high, low

        is_adaptive = isinstance(conc_res, list)
        block_dfs = []

        grid_iterator = master_grid if is_adaptive else [master_grid]
        conc_iterator = conc_res if is_adaptive else [conc_res]
        sm_iterator = sm_res if is_adaptive else [sm_res]

        for idx, slice_info in enumerate(grid_iterator):
            if is_adaptive:
                x_edges, y_edges, z_edges = slice_info.get('x_edges'), slice_info.get('y_edges'), slice_info.get('z_edges')
                c_val = conc_iterator[idx]
                s_val = sm_iterator[idx] if sm_iterator else None
            else:
                x_edges, y_edges, z_edges = slice_info[0], slice_info[1], slice_info[2]
                c_val = conc_iterator[0]
                s_val = sm_iterator[0] if sm_iterator else None

            # --- UNWRAP DICTIONARIES ---
            conc_grid = c_val['concentration'] if isinstance(c_val, dict) else c_val
            sec_grid = s_val['second_moment'] if isinstance(s_val, dict) else s_val

            if conc_grid is None: continue

            edges = {'x': x_edges, 'y': y_edges, 'z': z_edges}[fixed_dim]
            matching_indices = []
            for i in range(len(edges) - 1):
                if not is_range:
                    if edges[i] <= low < edges[i+1] or (i == len(edges)-2 and low == edges[-1]):
                        matching_indices.append(i)
                elif not (edges[i+1] <= low or edges[i] >= high):
                    matching_indices.append(i)

            if not matching_indices: continue

            if fixed_dim == 'x':
                dim1_edges, dim2_edges = y_edges, z_edges
                dim1_name, dim2_name = 'y', 'z'
            elif fixed_dim == 'y':
                dim1_edges, dim2_edges = x_edges, z_edges
                dim1_name, dim2_name = 'x', 'z'
            else: # 'z'
                dim1_edges, dim2_edges = x_edges, y_edges
                dim1_name, dim2_name = 'x', 'y'

            ny, nz = len(dim1_edges)-1, len(dim2_edges)-1
            s_conc, s_sec = np.zeros((ny, nz)), np.zeros((ny, nz)) if sec_grid is not None else None

            for i1 in range(ny):
                for i2 in range(nz):
                    vals_c, vals_s = [], []
                    for ifix in matching_indices:
                        if fixed_dim == 'x': coords = (ifix, i1, i2)
                        elif fixed_dim == 'y': coords = (i1, ifix, i2)
                        else: coords = (i1, i2, ifix)

                        if 0 <= coords[0] < conc_grid.shape[0] and 0 <= coords[1] < conc_grid.shape[1] and 0 <= coords[2] < conc_grid.shape[2]:
                            vals_c.append(conc_grid[coords])
                            if sec_grid is not None and 0 <= coords[0] < sec_grid.shape[0] and 0 <= coords[1] < sec_grid.shape[1] and 0 <= coords[2] < sec_grid.shape[2]:
                                vals_s.append(sec_grid[coords])

                    if vals_c:
                        s_conc[i1, i2] = np.nanmean(vals_c)
                        if s_sec is not None: s_sec[i1, i2] = np.nanmean(vals_s) if vals_s else np.nan

            d1_centers = 0.5 * (dim1_edges[:-1] + dim1_edges[1:])
            d2_centers = 0.5 * (dim2_edges[:-1] + dim2_edges[1:])
            block_data = []
            for i1 in range(ny):
                for i2 in range(nz):
                    row = {dim1_name: d1_centers[i1], dim2_name: d2_centers[i2],
                            'concentration': s_conc[i1, i2], 'second_moment': s_sec[i1, i2] if s_sec is not None else np.nan}
                    block_data.append(row)

            block_dfs.append(pd.DataFrame(block_data))

        return pd.concat(block_dfs, ignore_index=True) if block_dfs else pd.DataFrame()

    def get_profiles_x(self, master_grid, conc_res, sm_res, y0=0.0, z0=0.0):
        return self._extract_profile_data(master_grid, conc_res, sm_res, 'x', 'y', y0, 'z', z0)

    def get_profiles_y(self, master_grid, conc_res, sm_res, x0=0.0, z0=0.0):
        return self._extract_profile_data(master_grid, conc_res, sm_res, 'y', 'x', x0, 'z', z0)

    def get_profiles_z(self, master_grid, conc_res, sm_res, x0=0.0, y0=0.0):
        return self._extract_profile_data(master_grid, conc_res, sm_res, 'z', 'x', x0, 'y', y0)

    def get_slice_xy(self, master_grid, conc_res, sm_res, z0=0.0):
        return self._extract_slice_data(master_grid, conc_res, sm_res, 'z', z0)

    def get_slice_xz(self, master_grid, conc_res, sm_res, y0=0.0):
        return self._extract_slice_data(master_grid, conc_res, sm_res, 'y', y0)

    def get_slice_yz(self, master_grid, conc_res, sm_res, x0=0.0):
        return self._extract_slice_data(master_grid, conc_res, sm_res, 'x', x0)

    def get_max_cell_grids_over_time(self, concentration_doc=None, second_moment_doc=None,
                                    grid_doc=None, conc_file_name=None, sm_file_name=None,
                                    timesteps_list=None, printEvery=100, overwrite=False, **kwargs):
        """
        Resolves the maximum cell grids over time for an adaptive or uniform grid simulation.
        Concentration and second moment maxima are calculated separately, saved to different files,
        and registered as separate cache documents.
        """
        # ---------------------------------------------------------
        # 1. Resolve file paths
        # ---------------------------------------------------------
        if concentration_doc and second_moment_doc:
            conc_file = concentration_doc.resource
            sm_file = second_moment_doc.resource
            grid_params = concentration_doc.desc.get("grid_params")
        elif grid_doc and conc_file_name and sm_file_name:
            sim_dir = self.toolkit.path
            conc_file = os.path.join(sim_dir, conc_file_name)
            sm_file = os.path.join(sim_dir, sm_file_name)
            grid_params = None
        else:
            raise ValueError("Must provide either (concentration_doc AND second_moment_doc) "
                            "OR (grid_doc, conc_file_name, AND sm_file_name).")

        if timesteps_list is None:
            raise ValueError("timesteps_list must be provided.")

        # Define separate fingerprints for the output caches
        conc_fingerprint = {"conc_file": conc_file, "timesteps": sorted(timesteps_list), **kwargs}
        sm_fingerprint = {"sm_file": sm_file, "timesteps": sorted(timesteps_list), **kwargs}

        # Resolve cache types
        conc_type = self.toolkit.MAX_CONCENTRATION_GRID
        sm_type = self.toolkit.MAX_SECOND_MOMENT_GRID

        # Check cache
        conc_docs = self.toolkit.getCacheDocuments(type=conc_type, **conc_fingerprint)
        sm_docs = self.toolkit.getCacheDocuments(type=sm_type, **sm_fingerprint)

        do_conc = overwrite or not conc_docs
        do_sm = overwrite or not sm_docs

        if not do_conc and not do_sm:
            return conc_docs[0], sm_docs[0]

        # ---------------------------------------------------------
        # 2. Resolve grid document
        # ---------------------------------------------------------
        if grid_doc is not None:
            target_grid_doc = grid_doc
        elif grid_params is not None:
            grid_docs = self.toolkit.getCacheDocuments(type=self.toolkit.ADAPTIVE_GRID, **grid_params)
            if not grid_docs:
                raise ValueError(f"Could not find a grid document matching: {grid_params}")
            target_grid_doc = grid_docs[0]
        else:
            raise ValueError("Could not resolve grid document.")

        master_grid = target_grid_doc.getData()
        is_uniform = (isinstance(master_grid, (list, tuple)) and len(master_grid) == 3 and not isinstance(master_grid[0], dict))

        # ---------------------------------------------------------
        # 3. Initialize maximum arrays (Raw arrays for calculation)
        # ---------------------------------------------------------
        def init_raw_max():
            if is_uniform:
                nx, ny, nz = [len(e) - 1 for e in master_grid]
                return np.zeros((nx, ny, nz), dtype=np.float64)
            else:
                return [np.zeros((len(s["x_edges"])-1, len(s["y_edges"])-1, len(s["z_edges"])-1), dtype=np.float64)
                        for s in master_grid]

        raw_max_conc = init_raw_max() if do_conc else None
        raw_max_sm = init_raw_max() if do_sm else None

        # ---------------------------------------------------------
        # 4. Read and calculate maxima (Optimized HDF5 access)
        # ---------------------------------------------------------
        count = 0
        f_conc_h = h5py.File(conc_file, "r") if do_conc else None
        f_sm_h = h5py.File(sm_file, "r") if do_sm else None

        try:
            for i in timesteps_list:
                t = Decimal(format(i * self.toolkit.dt, ".12g")).normalize()
                t_str = f"{float(t):g}"

                # Process Concentration
                if do_conc and f_conc_h and t_str in f_conc_h:
                    item = f_conc_h[t_str]
                    if is_uniform:
                        np.maximum(raw_max_conc, item[:], out=raw_max_conc)
                    else:
                        # Optimization: Iterate only over existing slices
                        for slice_name in item.keys():
                            idx = int(slice_name.split('_')[1])
                            if idx < len(raw_max_conc):
                                np.maximum(raw_max_conc[idx], item[slice_name][:], out=raw_max_conc[idx])

                # Process Second Moment
                if do_sm and f_sm_h and t_str in f_sm_h:
                    item = f_sm_h[t_str]
                    if is_uniform:
                        np.maximum(raw_max_sm, item[:], out=raw_max_sm)
                    else:
                        for slice_name in item.keys():
                            idx = int(slice_name.split('_')[1])
                            if idx < len(raw_max_sm):
                                np.maximum(raw_max_sm[idx], item[slice_name][:], out=raw_max_sm[idx])

                count += 1
                if count % printEvery == 0:
                    print(f"Finished calculation for time step number {count}")
        finally:
            if f_conc_h: f_conc_h.close()
            if f_sm_h: f_sm_h.close()

        # ---------------------------------------------------------
        # 5. Wrap in dictionary and save (Preserving original format)
        # ---------------------------------------------------------
        handler = getHandler("max_cell_grids")

        def wrap_and_save(raw_data, key_name, default_file, cache_type, fingerprint):
            # Wrap raw arrays into the dictionary structure the handler/reader expects
            if is_uniform:
                final_data = {key_name: raw_data}
            else:
                final_data = [{key_name: arr} for arr in raw_data]

            default_path = os.path.join(self.toolkit.path, default_file)
            filepath = default_path if overwrite else self.toolkit._get_unique_path(default_path)
            handler.saveData(resource=final_data, fileName=filepath)
            return self.toolkit.addCacheDocument(
                type=cache_type, resource=filepath, dataFormat="max_cell_grids", desc=fingerprint
            )

        if do_conc:
            conc_doc = wrap_and_save(raw_max_conc, "concentration", "max_concentration_grid.h5", conc_type, conc_fingerprint)
        else:
            conc_doc = conc_docs[0]

        if do_sm:
            sm_doc = wrap_and_save(raw_max_sm, "second_moment", "max_second_moment_grid.h5", sm_type, sm_fingerprint)
        else:
            sm_doc = sm_docs[0]

        return conc_doc, sm_doc

    def get_results_for_timesteps(self, concentration_doc=None, second_moment_doc=None,
                                conc_h5_file=None, sm_h5_file=None, timesteps_list=None):
        """
        Retrieves simulation results for a list of saved timesteps from separate
        concentration and second moment files.
        
        Returns a list of dictionaries (one per timestep). If a timestep is entirely
        missing from both files, it returns None for that entry.
        """
        if timesteps_list is None:
            raise ValueError("timesteps_list must be provided.")

        # ---------------------------------------------------------
        # 1. Resolve File Paths
        # ---------------------------------------------------------
        conc_file = concentration_doc.resource if concentration_doc else conc_h5_file
        sm_file = second_moment_doc.resource if second_moment_doc else sm_h5_file

        if not conc_file or not sm_file:
            raise ValueError("Must provide both concentration and second moment sources "
                            "(either as documents or file paths).")

        results_list = []
        fields = ['concentration', 'second_moment']

        # ---------------------------------------------------------
        # 2. Processing Loop
        # ---------------------------------------------------------
        with h5py.File(conc_file, "r") as f_conc, h5py.File(sm_file, "r") as f_sm:
            for i in timesteps_list:
                t = Decimal(format(i * self.toolkit.dt, '.12g')).normalize()
                t_str = f"{float(t):g}"

                # If the timestep doesn't exist in either file, skip it
                if t_str not in f_conc and t_str not in f_sm:
                    results_list.append(None)
                    continue

                timestep_res = {}

                # Extract data for each field from its respective file
                for field, f_handle in zip(fields, [f_conc, f_sm]):
                    if t_str not in f_handle:
                        timestep_res[field] = None
                        continue

                    item = f_handle[t_str]

                    # Check if adaptive (contains 'slice_' keys) or uniform
                    if isinstance(item, h5py.Group) and any(k.startswith('slice_') for k in item.keys()):
                        # Adaptive: List of arrays (one per block)
                        slice_keys = sorted(k for k in item.keys() if k.startswith('slice_'))
                        timestep_res[field] = [item[sk][:] for sk in slice_keys]
                    elif isinstance(item, h5py.Dataset):
                        # Uniform: Single array
                        timestep_res[field] = item[:]
                    else:
                        timestep_res[field] = None

                results_list.append(timestep_res)

        return results_list

    def _calculate_clipped(self, grid_doc, nParticles, nTimesteps, initialVolume, sigma0,
                        Cr=0.3, mu=0.47, Cphi=1, savedt=1, tm_mode='mean',
                        printEvery=100, overwrite=False, **kwargs):
        """
        Calculate volumetric particle metrics for the clipped case where volume is constant.
        The particle volume is fixed at `initialVolume`.
        The concentration `phi` is a state variable updated according to:
        phi = phi - dt * (phi - phi_mean) / tm.
        """

        if not isinstance(savedt, (int, np.integer)) or savedt < 1:
            raise ValueError("savedt must be a positive integer")

        grid = grid_doc.getData()
        is_uniform = (isinstance(grid, (list, tuple)) and len(grid) == 3 and not isinstance(grid[0], dict))

        # --- Calculate constant cell volume and f ---
        if is_uniform:
            x_e, y_e, z_e = grid
            cell_volume = (x_e[1] - x_e[0]) * (y_e[1] - y_e[0]) * (z_e[1] - z_e[0])
        else:
            block = grid[0]
            cell_volume = (block['x_edges'][1] - block['x_edges'][0]) * \
                          (block['y_edges'][1] - block['y_edges'][0]) * \
                          (block['z_edges'][1] - block['z_edges'][0])

        particle_prob = initialVolume / cell_volume

        results_file = os.path.join(self.toolkit.path, self.toolkit.secondMomentFileName)
        results_file = self.toolkit._get_unique_path(results_file)

        sim_fingerprint = {
            "grid_params": grid_doc.desc,
            "physics": {
                "dt": self.toolkit.dt,
                "initialVolume": initialVolume,
                "sigma0": sigma0,
                "Cr": Cr,
                "mu": mu,
                "Cphi": Cphi,
            },
            "config": {
                "nParticles": nParticles,
                "nTimesteps": nTimesteps,
                "savedt": savedt,
                "tm_mode": tm_mode,
                "model": "clipped"
            },
            **kwargs
        }
        existing_C = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=savedt, path=self.toolkit.path)
        existing_sims = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)

        if existing_sims:
            if overwrite:
                results_file = existing_sims[0]["desc"]["config"]["results_file"]
            else:
                print(f"Found existing document: {existing_sims[0].resource}")
                return existing_C, existing_sims
        else:
            # test if there is a non-averaged doc
            if not existing_C:
                grid_file = os.path.join(self.toolkit.path, self.toolkit.concentrationGridFileName)
                grid_file = self.toolkit._get_unique_path(grid_file)
                self._average_grid_data(
                    input_path=self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                        grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=1, path=self.toolkit.path)[0]["resource"], 
                    savedt=savedt, 
                    output_filename=grid_file, 
                    doc_dype=self.toolkit.CONCENTRATION_GRID,
                    grid_params=grid_doc.desc, 
                    nTimesteps=nTimesteps)
                existing_C = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_GRID,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, savedt=savedt, path=self.toolkit.path)

            sim_fingerprint["config"]["savedt"] = 1
            existing_sims_1 = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)
            sim_fingerprint["config"]["savedt"] = savedt
            if existing_sims_1:
                self._average_grid_data(
                    input_path=existing_sims_1[0]["resource"], 
                    output_filename=results_file, 
                    doc_dype=self.toolkit.SECOND_MOMENT_GRID,
                    **sim_fingerprint)
                existing_sims = self.toolkit.getCacheDocuments(type=self.toolkit.SECOND_MOMENT_GRID, **sim_fingerprint)
                return existing_C, existing_sims

        sim_fingerprint["config"]["results_file"] = results_file
        sigma0_sqrd = sigma0**2

        # State variables
        phi = np.zeros(nParticles)
        initialized = np.zeros(nParticles, dtype=bool)
        d_r_sqrd = np.ones(nParticles) * sigma0_sqrd
        sigma_r_sqrd = np.ones(nParticles) * sigma0_sqrd
        t0 = np.zeros(nParticles)

        uniform_accumulator = None
        block_accumulators = {} if not is_uniform else None
        occupied_blocks = set()
        interval_steps = 0
        map_path = self.toolkit.getCacheDocuments(type=self.toolkit.CONCENTRATION_MAPPING,
                     grid_params=grid_doc.desc, nTimesteps=nTimesteps, path=self.toolkit.path)[0]["resource"]

        C_grid_path = existing_C[0].resource
        with h5py.File(results_file, "w") as f, h5py.File(C_grid_path, "r") as f_conc:
            for i in range(1, nTimesteps + 1):
                t = Decimal(format(i * self.toolkit.dt, ".12g")).normalize()
                t_str = f"{float(t):g}"

                (
                    active_ids,
                    positions,
                    mass,
                    age,
                    sigma_sqrd,
                    particlesTL,
                    particlesEpsilon
                ) = self._getParticles(t, i)

                if len(active_ids) > 0:
                    # --- Initialize phi for new particles ---
                    newly_active = active_ids[~initialized[active_ids]]
                    if len(newly_active) > 0:
                        mask_new = ~initialized[active_ids]
                        phi[newly_active] = mass[mask_new] / initialVolume
                        initialized[active_ids] = True

                    phi_active = phi[active_ids]
                    d_r_active = d_r_sqrd[active_ids]
                    sig_r_active = sigma_r_sqrd[active_ids]
                    t0_active = t0[active_ids]

                    # --- Adaptive block assignment ---
                    block_indices = None
                    valid_mask = None
                    if not is_uniform:
                        x_bounds = np.array([b["x_edges"][0] for b in grid] + [grid[-1]["x_edges"][-1]])
                        block_indices = np.digitize(positions[:, 0], x_bounds) - 1
                        block_indices[positions[:, 0] == x_bounds[-1]] = len(grid) - 1
                        valid_mask = (block_indices >= 0) & (block_indices < len(grid))

                    # --- STEP 1: Concentration ---
                    with h5py.File(map_path, "r") as f_map:
                        phi_mean = f_map[t_str][:]

                    # --- STEP 2: Physics and volume evolution ---
                    t0_active, d_r_active, sig_r_active, tm = self.calculator.updatePhysicsState(
                        t0_active=t0_active,
                        d_r_active=d_r_active,
                        sig_r_active=sig_r_active,
                        sigma0_sqrd=sigma0_sqrd,
                        Cr=Cr,
                        mu=mu,
                        Cphi=Cphi,
                        dt=self.toolkit.dt,
                        particlesEpsilon=particlesEpsilon,
                        age=age,
                        sigma_sqrd=sigma_sqrd,
                        particlesTL=particlesTL,
                        warn=False
                    )
                    tm = self.calculator.adjustTmByCell(positions, tm, grid, block_indices=block_indices, valid_mask=valid_mask, mode=tm_mode)

                    # Update phi according to the clipped rule
                    phi_active = phi_active - self.toolkit.dt * (phi_active - phi_mean) / tm
                    phi[active_ids] = phi_active

                    # --- STEP 3: Second moment ---
                    # Load concentration grid for the current timestep
                    if is_uniform:
                        results = f_conc[t_str][:]
                    else:
                        results = [f_conc[t_str][f"slice_{idx:03d}"][:] for idx in range(len(grid))]

                    if is_uniform:
                        edges = grid
                        n_particles_grid, _ = np.histogramdd(positions, bins=edges)
                        sum_phi_grid, _ = np.histogramdd(positions, bins=edges, weights=phi_active)
                        sum_phi_sq_grid, _ = np.histogramdd(positions, bins=edges, weights=phi_active**2)

                        ov_grid = (n_particles_grid * initialVolume) / cell_volume
                        # Assuming OV < 1 as per user instruction
                        denom = 1.0 - ov_grid
                        c_low_grid = (results - particle_prob * sum_phi_grid) / denom
                        second_moments = (1.0 - ov_grid) * (c_low_grid**2) + particle_prob * sum_phi_sq_grid
                    else:
                        second_moments = []
                        for idx, block in enumerate(grid):
                            x_edges, y_edges, z_edges = block['x_edges'], block['y_edges'], block['z_edges']

                            # Mask for particles in this block
                            block_mask = (block_indices == idx) & valid_mask
                            if not np.any(block_mask):
                                second_moments.append(np.zeros((len(x_edges)-1, len(y_edges)-1, len(z_edges)-1)))
                                continue

                            block_pos = positions[block_mask]
                            block_phi = phi_active[block_mask]

                            n_p_block, _ = np.histogramdd(block_pos, bins=[x_edges, y_edges, z_edges])
                            sum_phi_block, _ = np.histogramdd(block_pos, bins=[x_edges, y_edges, z_edges], weights=block_phi)
                            sum_phi_sq_block, _ = np.histogramdd(block_pos, bins=[x_edges, y_edges, z_edges], weights=block_phi**2)

                            ov_block = (n_p_block * initialVolume) / cell_volume
                            # Assuming OV < 1 as per user instruction
                            denom = 1.0 - ov_block

                            # results[idx] is the concentration grid for this block
                            res_grid = np.asarray(results[idx])

                            c_low_block = (res_grid - particle_prob * sum_phi_block) / denom

                            sm_block = (1.0 - ov_block) * (c_low_block**2) + particle_prob * sum_phi_sq_block
                            second_moments.append(sm_block)

                    # Update state
                    d_r_sqrd[active_ids] = d_r_active
                    sigma_r_sqrd[active_ids] = sig_r_active
                    t0[active_ids] = t0_active

                    # --- STEP 4: Accumulate ---
                    if is_uniform:
                        if uniform_accumulator is None:
                            # Initialize with zeros based on the shape of the first result
                            uniform_accumulator = np.zeros_like(second_moments)

                        # Direct NumPy addition (in-place)
                        np.add(uniform_accumulator, second_moments, out=uniform_accumulator)
                    else:
                        for idx, sm_block in enumerate(second_moments):
                            # An unoccupied block (all zeros) is skipped to save memory/time
                            if not np.any(sm_block):
                                continue

                            if idx not in block_accumulators:
                                block_accumulators[idx] = np.zeros_like(sm_block)

                            # Direct NumPy addition (in-place)
                            np.add(block_accumulators[idx], sm_block, out=block_accumulators[idx])
                            occupied_blocks.add(idx)

                # -------------------------------------------------
                # STEP 5: Interval management and saving
                # -------------------------------------------------

                interval_steps += 1
                if interval_steps == savedt:
                    # Pass the uniform_accumulator explicitly to the save function
                    self._save_interval(f, t_str, interval_steps, is_uniform,
                                        occupied_blocks, block_accumulators,
                                        uniform_accumulator=uniform_accumulator)
                    interval_steps = 0

                if i % printEvery == 0:
                    print(f"Completed timestep {i} (t={t})")


        if not existing_sims:
            existing_sims = [
                self.toolkit.addCacheDocument(
                    type=self.toolkit.SECOND_MOMENT_GRID,
                    resource=results_file,
                    dataFormat="h5",
                    desc=sim_fingerprint
                )
            ]
        return existing_C, existing_sims

    def _average_grid_data(self, input_path, output_filename, doc_dype, savedt=None, config=None, **kwargs):
        """
        Performs temporal averaging on a grid dataset (Concentration or Second Moment).
        
        Args:
            input_path: The file containing the raw data (saved every timestep).
            savedt (int): The averaging interval.
            output_filename (str): Path to save the averaged results. 
            **kwargs: Additional metadata for the output cache document.
            
        Returns:
            CacheDocument: The registered document for the averaged data.
        """
        print(f"Calculating average using existing data in {input_path}")
        
        fingerprint = {"path":self.toolkit.path, "source_file": input_path,"config": config, **kwargs} if savedt is None else \
                      {"path":self.toolkit.path, "source_file": input_path,"savedt": savedt, **kwargs}
        savedt = config["savedt"] if savedt is None else savedt
        # 1. Determine if grid is Uniform or Adaptive by inspecting the first timestep
        with h5py.File(input_path, "r") as f_in:
            # Get the first available timestep key
            first_t = list(f_in.keys())[0]
            item = f_in[first_t]
            is_uniform = isinstance(item, h5py.Dataset)

            # Determine the total number of timesteps
            all_timesteps = sorted(f_in.keys(), key=lambda x: float(x))
            n_timesteps = len(all_timesteps)

        # 2. Perform Averaging and Save during calculation
        with h5py.File(input_path, "r") as f_in, h5py.File(output_filename, "w") as f_out:
            accumulator = None
            count = 0

            # For adaptive grids, we track which slices are active in the current interval
            adaptive_slices = set()
            block_accumulators = {}

            for t_str in all_timesteps:
                data_item = f_in[t_str]

                if is_uniform:
                    # --- Uniform Logic ---
                    val = data_item[:]
                    if accumulator is None:
                        accumulator = np.zeros_like(val)
                    np.add(accumulator, val, out=accumulator)
                else:
                    # --- Adaptive Logic ---
                    # data_item is a group containing 'slice_xxx'
                    for slice_name in data_item.keys():
                        val = data_item[slice_name][:]
                        if slice_name not in block_accumulators:
                            block_accumulators[slice_name] = np.zeros_like(val)

                        np.add(block_accumulators[slice_name], val, out=block_accumulators[slice_name])
                        adaptive_slices.add(slice_name)

                count += 1

                # Save interval
                if count == savedt:
                    if is_uniform:
                        # Calculate average and save as a dataset
                        avg_val = accumulator / count
                        f_out.create_dataset(t_str, data=avg_val, compression="lzf")
                        accumulator.fill(0)
                    else:
                        # Calculate average and save as a group of slices
                        grp_out = f_out.create_group(t_str)
                        for s_name in adaptive_slices:
                            avg_val = block_accumulators[s_name] / count
                            grp_out.create_dataset(s_name, data=avg_val, compression="lzf")
                            block_accumulators[s_name].fill(0)
                        adaptive_slices.clear()

                    count = 0

            # 3. Handle the final incomplete interval
            if count > 0:
                if is_uniform:
                    avg_val = accumulator / count
                    f_out.create_dataset(all_timesteps[-1], data=avg_val, compression="lzf")
                else:
                    grp_out = f_out.create_group(all_timesteps[-1])
                    for s_name in adaptive_slices:
                        avg_val = block_accumulators[s_name] / count
                        grp_out.create_dataset(s_name, data=avg_val, compression="lzf")

        # 4. Register the new averaged file in the project cache

        self.toolkit.addCacheDocument(
            type=doc_dype,
            resource=output_filename,
            dataFormat="h5",
            desc=fingerprint
        )


class volumetricParticle(abstractToolkit):
    toolkitName = "VolumetricParticle"

    def __init__(self, projectName, path, dt, source="openFOAM", model="VPA", **kwargs):
        super().__init__(projectName=projectName, toolkitName=self.toolkitName, **kwargs)
        if os.path.isabs(path):
            self.path = path
        else:
            self.path = os.path.join(self.FilesDirectory, path)

        os.makedirs(self.path, exist_ok=True)

        self.dt = dt
        self.source = source
        self.t = dt
        self.of = toolkitHome.getToolkit(toolkitHome.SIMULATIONS_OPENFOAM, projectName=projectName)
        self.concentrationGridFileName = "concentration_grid.h5"
        self.concentrationMappingFileName = "concentration_mapping.h5"
        self.secondMomentFileName = "second_moment.h5"
        self.adaptiveGridFileName = "adaptive_grid.h5"
        self.uniformGridFileName = "uniform_grid.h5"
        self._analysis = volumetricParticleAnalysis(self)
        self.ADAPTIVE_GRID = "adaptive_grid"
        self.UNIFORM_GRID = "uniform_grid"
        self.MAX_CONCENTRATION_GRID = "max_concentration_grid"
        self.MAX_SECOND_MOMENT_GRID = "max_second_moment_grid"
        self.CONCENTRATION_GRID = "concentration_grid"
        self.SECOND_MOMENT_GRID = "second_moment_grid"
        self.CONCENTRATION_MAPPING = "concentration_mapping"
        self.model = model

    @property
    def analysis(self):
        return self._analysis
    
    def _get_unique_path(self, filepath):
        """
        Checks if a file exists and appends a counter if it does.
        Example: grid.h5 -> grid_1.h5 -> grid_2.h5
        """
        if not os.path.exists(filepath):
            return filepath

        root, ext = os.path.splitext(filepath)
        counter = 1
        while os.path.exists(f"{root}_{counter}{ext}"):
            counter += 1

        return f"{root}_{counter}{ext}"
