"""Batched chart hook. Unchanged inputs skip rendering. All dependencies recorded per panel."""
from plate import *
import diagnostics,response,scene,controls
def main():
 for group in [diagnostics,response,scene,controls]:
  group.run()
 catalog()
if __name__=='__main__':main()
