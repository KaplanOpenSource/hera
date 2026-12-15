import { Add } from '@mui/icons-material';
import { Button, Menu, MenuItem } from '@mui/material';
import { useState } from 'react';

// One hidden box the Add menu can bring back.
export interface AppletHiddenChoice {
  id: string;
  label: string;
}

// The Add menu of the layout editor: a new text, or a hidden box back.
export const AppletLayoutAddMenu = ({
  hiddenChoices,
  onAddText,
  onRestore,
}: {
  hiddenChoices: AppletHiddenChoice[],
  onAddText: () => void,
  onRestore: (id: string) => void,
}) => {
  const [anchor, setAnchor] = useState<HTMLElement | null>(null);

  const addText = () => {
    setAnchor(null);
    onAddText();
  };

  const restore = (id: string) => {
    setAnchor(null);
    onRestore(id);
  };

  return (
    <>
      <Button size="small" startIcon={<Add />} onClick={e => setAnchor(e.currentTarget)}>
        Add
      </Button>
      <Menu anchorEl={anchor} open={anchor !== null} onClose={() => setAnchor(null)}>
        <MenuItem onClick={addText}>Text</MenuItem>
        {hiddenChoices.map(choice => (
          <MenuItem key={choice.id} onClick={() => restore(choice.id)}>{choice.label}</MenuItem>
        ))}
      </Menu>
    </>
  );
};
