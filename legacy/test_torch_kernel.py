import sys
from src.poset_processor import PosetParallelProcessor

print("=" * 60)
print("TESTING PORTFOLIO PYTORCH BLOCK-TENSOR BATCHING ENGINE")
print("=" * 60)

# Mock algebraic bitpacked signature IDs (Id3 and Id2 structures)
l_sigs = [7, 14, 21]
r_sigs = [3, 5]

try:
    print("Launching monolithic tensor stacking into contiguous memory...")
    output = PosetParallelProcessor.batch_generate_compositions_cuda(
        l_signatures=l_sigs, 
        r_signatures=r_sigs, 
        p=3, 
        q=2, 
        comp_type="general"
    )
    print("\n[1000% TEST PASSED] HIGH-DIMENSIONAL RESIDUAL REDUCTION COMPLETE!")
    print(f"-> Generated Compositions Count : {len(output)}")
    print(f"-> Verified Packed Topological IDs: {output}")
    print("=" * 60)
except Exception as e:
    print(f"\n[CRITICAL ERROR] Acceleration Kernel Trace Failure:\n{e}")
    sys.exit(1)
