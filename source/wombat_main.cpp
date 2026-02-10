
#include "tree_main_cmdline.hpp"
static tree_main_cmdline args; // Command line switches and arguments
#include "do_wombat.hpp"
// #include "do_primary.hpp"
#include "do_secondary.hpp"

int wombat_main(int argc, char *argv[])
{
    args.parse(argc, argv);
    ios::sync_with_stdio(false); // No sync with stdio -> faster

    treeFrame frame = do_wombat_primary();
    
    
    return 0;
}