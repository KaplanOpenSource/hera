import { Box, Menu, MenuItem, SxProps, Theme } from '@mui/material';
import { MouseEvent, useState } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { appletPath } from '../../shared/projectPath';
import { useViewSettingsStore } from '../../stores/useViewSettingsStore';
import { OpenAppletButtonIcon } from './OpenAppletButtonIcon';

const TITLE = 'Open as applet in a new tab (shows the saved workflow, right click for options)';

// Opens a workflow document's applet page in a new browser tab, optionally saving first.
export const OpenAppletButton = ({
  projectName,
  docId,
  isChanged,
  save,
  sx,
}: {
  projectName: string,
  docId: string,
  // True when the open document has unsaved edits.
  isChanged?: boolean,
  // Persists the current document; awaited before opening when saving is requested.
  save?: () => Promise<void>,
  sx?: SxProps<Theme>,
}) => {
  const [menuAnchor, setMenuAnchor] = useState<{ x: number, y: number } | null>(null);
  const saveBeforeOpen = useViewSettingsStore(state => state.viewSettings.alwaysSaveBeforeRun);
  const setViewSettings = useViewSettingsStore(state => state.setViewSettings);

  const canSave = Boolean(save);
  // Only save on click when there is something to save.
  const saveOnClick = saveBeforeOpen && canSave && Boolean(isChanged);

  const doOpen = async (withSave: boolean) => {
    const address = appletPath(projectName, docId);
    if (!withSave || !save) {
      window.open(address, '_blank');
      return;
    }
    // Open the tab inside the click; browsers may block it after the save.
    const tab = window.open('', '_blank');
    await save();
    if (tab) {
      tab.location.href = address;
    } else {
      window.open(address, '_blank');
    }
  };

  const openMenu = (e: MouseEvent) => {
    e.preventDefault();
    setMenuAnchor({ x: e.clientX, y: e.clientY });
  };

  const closeMenu = () => {
    return setMenuAnchor(null);
  };

  const openFromMenu = (withSave: boolean) => {
    closeMenu();
    doOpen(withSave);
  };

  const setSaveBeforeOpen = (value: boolean) => {
    setViewSettings({ alwaysSaveBeforeRun: value });
    closeMenu();
  };

  let anchorPosition: { top: number, left: number } | undefined = undefined;
  if (menuAnchor) {
    anchorPosition = { top: menuAnchor.y, left: menuAnchor.x };
  }

  return (
    <>
      {/* The context menu lives on the wrapper, like the Run button's. */}
      <Box component="span" onContextMenu={openMenu} sx={{ display: 'inline-flex' }}>
        <ButtonTooltip
          title={TITLE}
          aria-label={TITLE}
          onClick={() => doOpen(saveOnClick)}
          sx={sx}
        >
          <OpenAppletButtonIcon showSaveBadge={saveBeforeOpen && canSave} />
        </ButtonTooltip>
      </Box>
      <Menu
        open={Boolean(menuAnchor)}
        onClose={closeMenu}
        anchorReference="anchorPosition"
        anchorPosition={anchorPosition}
      >
        <MenuItem onClick={() => openFromMenu(false)}>
          Open applet
        </MenuItem>
        {canSave && (
          <MenuItem onClick={() => openFromMenu(true)} disabled={!isChanged}>
            Save and open applet
          </MenuItem>
        )}
        {canSave && !saveBeforeOpen && (
          <MenuItem onClick={() => setSaveBeforeOpen(true)}>
            Auto save before run
          </MenuItem>
        )}
        {canSave && saveBeforeOpen && (
          <MenuItem onClick={() => setSaveBeforeOpen(false)}>
            Stop auto save before run
          </MenuItem>
        )}
      </Menu>
    </>
  );
};
