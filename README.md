# DHFSlicer


This is the implementation for paper [DHFSlicer: Double Height-Field Slicing For Milling Fixed-Height Materials](https://www.cs.ubc.ca/labs/imager/tr/2020/DHFSlicer/)

### Dependencies

- libigl
- Gurobi

### Running

Parameters:
   
    -accuracy [] 
	    voxel_size = accuracy * bb_diagonal
	    ray_offset = voxel_size 
	    default: 0.005 (0.5%)

    -thickness []
	    use this flag to specify absolute value for thickness

    -percentage []
	    use this flag to specify relative value for thickness
	    thickness = percentage * bb_diagonal
	    default: 0.1 (10%)

    -thin []
	    use this flag to specify the thin threshold to avoid thin parts
	    thin_threshold = thin * bb_diagonal
	    default: 0.01 (1%)

    -area_percentage []
	    use this flag to ignore small occluded regions when decomposing
	    area_ignore = area_percentage * total_surface_area
	    default: 0.00025 (0.025%)

    -small_block []
	    use this flag to determine if a block is valid or not
	    also could be used to trigger expose cut
	    default: 0.05 (5%)

    -size []
	    use this flag to specify the size of normalized model
	    default: 150

    -no_normalize
	    disable normalization of input model

    -decompose
	    enable decomposition process

    -slicing 
	    enable slicing process
 
    -registration
	    enable registration process

    -deform
	    enable deformation process

    -packing
	    enable packing process

    -length []
	    use this flag to specify the length of canvas (used for packing)

    -width []
	    use this flag to specify the width of canvas (used for packing)

    -spacing []
	    use this flag to specify the spacing between each slice when packing

    -measure
	    enable measuring process

    -single_dir [dir_idx] [slice_count]
	    ablation study: use this flag to slice input using specific single direction uniformly (decomposition and slicing process)

    -naive_slicing [dir_idx]
 	    ablation study: use this flag to slice input blocks greedyly (from nearest hitting position; and from furthest hitting position by thickness)

    -wave_len
	    registration: wave length

    -cone_angle
	    registration: cone angle

    -smooth_region
	    registration: smooth region from the boundary

    -disable_reg_debug
	    registration: disable exporting debug info

    -disable_debug:
	    disable exporting debug info for decomposition
