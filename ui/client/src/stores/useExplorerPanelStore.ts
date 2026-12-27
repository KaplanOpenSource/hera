import { create } from 'zustand';

type ExplorerPanelStore = {
  treeCollapsed: boolean,
  setTreeCollapsed: (collapsed: boolean) => void,
};

// Whether the workspace explorer side panel is folded.
export const useExplorerPanelStore = create<ExplorerPanelStore>((set) => {
  return {
    treeCollapsed: false,
    setTreeCollapsed: (collapsed) => {
      return set({ treeCollapsed: collapsed });
    },
  };
});
