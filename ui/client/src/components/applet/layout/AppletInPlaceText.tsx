import { Box, InputBase } from '@mui/material';
import { TypographyVariant } from '@mui/material/styles';
import { FocusEvent, MouseEvent, ReactNode, useRef, useState } from 'react';
import { BOX_GRID_NO_DRAG_CLASS } from '../../../elements/boxGrid/BoxGrid';

// A press that moved more than this many pixels was a drag, not a click.
const CLICK_SLOP = 4;

// The caret goes to the end of the words when typing starts.
const caretToEnd = (e: FocusEvent<HTMLInputElement | HTMLTextAreaElement>) => {
  const end = e.target.value.length;
  e.target.setSelectionRange(end, end);
};

// Words in the layout editor shown as on the page; a click lets the author type them in place.
export const AppletInPlaceText = ({
  text,
  setText,
  ariaLabel,
  placeholder,
  variant,
  multiline = false,
  children,
}: {
  text: string,
  setText: (text: string) => void,
  ariaLabel: string,
  placeholder: string,
  variant: TypographyVariant,
  multiline?: boolean,
  // What shows while the author is not typing.
  children: ReactNode,
}) => {
  const [typing, setTyping] = useState(false);
  const pressAt = useRef<{ x: number, y: number } | null>(null);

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
          multiline={multiline}
          fullWidth
          autoFocus
          placeholder={placeholder}
          slotProps={{ input: { 'aria-label': ariaLabel } }}
          value={text}
          onChange={e => setText(e.target.value)}
          onFocus={caretToEnd}
          onBlur={() => setTyping(false)}
          sx={{ typography: variant, p: 0, cursor: 'text', '& .MuiInputBase-input': { p: 0 } }}
        />
      )}
      {!typing && (
        <Box onMouseDown={press} onClick={release} sx={{ width: 'fit-content', maxWidth: '100%', cursor: 'text' }}>
          {children}
        </Box>
      )}
    </>
  );
};
