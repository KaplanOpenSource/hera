import { ChevronLeft, ChevronRight } from '@mui/icons-material';
import { ButtonBase, SxProps, Theme, Tooltip } from '@mui/material';
import { useEffect, useState } from 'react';
import { createPortal } from 'react-dom';
import { useExplorerPanelStore } from '../../stores/useExplorerPanelStore';
import { LayoutModel } from './LayoutModel';

const BUTTON_SX: SxProps<Theme> = {
  position: 'absolute',
  top: '50%',
  left: 0,
  transform: 'translateY(-50%)',
  // Above the separator's own wider hit area.
  zIndex: 2,
  width: '100%',
  height: 56,
  color: 'text.secondary',
  cursor: 'pointer',
  '&:hover': { color: 'primary.main' },
  // A tall thin arrow; its empty sides must not take clicks from the panels.
  '& svg': { fontSize: 18, transform: 'scaleY(1.8)', pointerEvents: 'none' },
};

// The fold button, drawn inside the separator beside the workspace explorer.
export const ExplorerSeparatorButton = ({
  layout,
  root,
}: {
  layout: LayoutModel,
  // The element the layout is drawn in.
  root: HTMLElement | null,
}) => {
  const { treeCollapsed, setTreeCollapsed } = useExplorerPanelStore();
  const [separator, setSeparator] = useState<Element | null>(null);
  const [button, setButton] = useState<HTMLButtonElement | null>(null);

  // flexlayout draws the separator on its own schedule, so watch for it.
  useEffect(() => {
    if (!root) return;
    const find = () => {
      setSeparator(root.querySelector(`[data-layout-path="${layout.treeSeparatorPath()}"]`));
    };
    find();
    const observer = new MutationObserver(find);
    observer.observe(root, { childList: true, subtree: true, attributeFilter: ['data-layout-path'] });
    return () => observer.disconnect();
  }, [root, layout]);

  // The separator cancels touches natively, which would swallow a tap on the button.
  useEffect(() => {
    if (!button) return;
    const keepTouch = (event: Event) => event.stopPropagation();
    button.addEventListener('touchstart', keepTouch);
    return () => button.removeEventListener('touchstart', keepTouch);
  }, [button]);

  let label = 'Collapse workspace explorer';
  if (treeCollapsed) {
    label = 'Expand workspace explorer';
  }

  return (
    <>
      {separator && createPortal(
        <Tooltip title={label} placement="right">
          <ButtonBase
            ref={setButton}
            onClick={() => setTreeCollapsed(!treeCollapsed)}
            sx={BUTTON_SX}
          >
            {treeCollapsed && <ChevronRight />}
            {!treeCollapsed && <ChevronLeft />}
          </ButtonBase>
        </Tooltip>,
        separator,
      )}
    </>
  );
};
