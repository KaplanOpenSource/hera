import { Box, InputBase, Typography } from '@mui/material';
import { FocusEvent, MouseEvent, useRef, useState } from 'react';
import { AppletTextSize } from './AppletLayout';
import { BOX_GRID_NO_DRAG_CLASS } from '../../../elements/boxGrid/BoxGrid';
import { AppletTextItem, VARIANT_OF_SIZE } from './AppletTextItem';

// A press that moved more than this many pixels was a drag, not a click.
const CLICK_SLOP = 4;

// The caret goes to the end of the words when typing starts.
const caretToEnd = (e: FocusEvent<HTMLInputElement | HTMLTextAreaElement>) => {
  const end = e.target.value.length;
  e.target.setSelectionRange(end, end);
};

// A text box in the layout editor: it looks as on the page; a click lets the author type in place.
export const AppletTextItemEditor = ({
  text,
  size,
  setText,
}: {
  text: string,
  size: AppletTextSize,
  setText: (text: string) => void,
}) => {
  const [typing, setTyping] = useState(false);
  const pressAt = useRef<{ x: number, y: number } | null>(null);
  const variant = VARIANT_OF_SIZE[size] ?? 'body1';

  const press = (e: MouseEvent) => {
    pressAt.current = { x: e.clientX, y: e.clientY };
  };

  // Starts typing only when the press did not move, so a drag never starts it.
  const release = (e: MouseEvent) => {
    const start = pressAt.current;
    pressAt.current = null;
    if (start && Math.hypot(e.clientX - start.x, e.clientY - start.y) > CLICK_SLOP) {
      return;
    }
    setTyping(true);
  };

  return (
    <>
      {typing && (
        <InputBase
          className={BOX_GRID_NO_DRAG_CLASS}
          multiline
          fullWidth
          autoFocus
          placeholder="Text"
          slotProps={{ input: { 'aria-label': 'Text' } }}
          value={text}
          onChange={e => setText(e.target.value)}
          onFocus={caretToEnd}
          onBlur={() => setTyping(false)}
          sx={{ typography: variant, p: 0, cursor: 'text', '& .MuiInputBase-input': { p: 0 } }}
        />
      )}
      {!typing && (
        <Box onMouseDown={press} onClick={release}>
          {text !== '' && <AppletTextItem text={text} size={size} />}
          {text === '' && <Typography variant={variant} color="text.disabled">Text</Typography>}
        </Box>
      )}
    </>
  );
};
