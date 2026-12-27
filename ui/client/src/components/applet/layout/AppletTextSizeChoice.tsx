import { ToggleButton, ToggleButtonGroup, Tooltip } from '@mui/material';
import { AppletTextSize } from './AppletLayout';

const SIZE_LABELS: { [size: string]: string } = {
  [AppletTextSize.Small]: 'Small',
  [AppletTextSize.Normal]: 'Normal',
  [AppletTextSize.Heading]: 'Heading',
};

// The size of a text box, as three small buttons.
export const AppletTextSizeChoice = ({
  size,
  setSize,
}: {
  size: AppletTextSize,
  setSize: (size: AppletTextSize) => void,
}) => {
  const choose = (chosen: AppletTextSize | null) => {
    if (chosen) {
      setSize(chosen);
    }
  };

  return (
    <ToggleButtonGroup
      size="small"
      exclusive
      aria-label="Text size"
      value={size}
      onChange={(_e, chosen) => choose(chosen)}
    >
      {Object.values(AppletTextSize).map(option => (
        <Tooltip key={option} title={SIZE_LABELS[option]} disableInteractive>
          <ToggleButton value={option} aria-label={SIZE_LABELS[option]} sx={{ py: 0, px: 0.75, lineHeight: 1.6 }}>
            {SIZE_LABELS[option].charAt(0)}
          </ToggleButton>
        </Tooltip>
      ))}
    </ToggleButtonGroup>
  );
};
