import { Menu, MenuItem } from '@mui/material';

// One hidden box the Add menu can bring back.
export interface AppletHiddenChoice {
  id: string;
  label: string;
}

// The Add menu of the layout editor, opened by its owner at an anchor: a new text, or a hidden box back.
export const AppletLayoutAddMenu = ({
  anchor,
  hiddenChoices,
  onAddText,
  onRestore,
  onClose,
}: {
  anchor: HTMLElement | null,
  hiddenChoices: AppletHiddenChoice[],
  onAddText: () => void,
  onRestore: (id: string) => void,
  onClose: () => void,
}) => {
  return (
    <Menu anchorEl={anchor} open={anchor !== null} onClose={onClose}>
      <MenuItem onClick={onAddText}>Text</MenuItem>
      {hiddenChoices.map(choice => (
        <MenuItem key={choice.id} onClick={() => onRestore(choice.id)}>{choice.label}</MenuItem>
      ))}
    </Menu>
  );
};
